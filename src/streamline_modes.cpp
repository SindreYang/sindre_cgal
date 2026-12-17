// CGAL 6.2.1 原生三角向量场和基于 Delaunay 空圆的自动布线。
#include "streamline_fields.h"
#include <boost/random/variate_generator.hpp>
#include <CGAL/Robust_weighted_circumcenter_filtered_traits_2.h>
#include <CGAL/Stream_lines_2.h>
#include <CGAL/Triangular_field_2.h>
#include <memory>
#include <numeric>
#include <set>

namespace {
using K=CGAL::Robust_circumcenter_filtered_traits_2<compas::Kernel>;
using Point=K::Point_2;
using Vector=K::Vector_2;
using streamline::Rows;
constexpr double internal_span=4096.;
constexpr Eigen::Index max_samples=250'000;
constexpr int max_trials_limit=1'000'000;

struct Box {
    Eigen::Vector2d low,high,extent;
    double unit;

    Box(Eigen::Vector2d minimum,Eigen::Vector2d maximum)
        : low(minimum),high(maximum),extent(maximum-minimum),unit(extent.maxCoeff()/internal_span)
    {
        if (!low.allFinite() || !high.allFinite() || !extent.allFinite()
            || !(extent.minCoeff()>0.) || !std::isnormal(unit))
            throw std::invalid_argument("Field bounds cannot be represented at one finite uniform scale");
    }

    Point to_local(const Eigen::Vector2d& p) const
    {
        return {(p.x()-low.x())/unit,(p.y()-low.y())/unit};
    }

    Point to_world(const Point& p) const
    {
        const auto x=std::fma(p.x(),unit,low.x()), y=std::fma(p.y(),unit,low.y());
        if (!std::isfinite(x) || !std::isfinite(y))
            throw std::overflow_error("Streamline output is not finite in world coordinates");
        return {std::clamp(x,low.x(),high.x()),std::clamp(y,low.y(),high.y())};
    }

    double local_step(double step) const
    {
        const auto scaled=step/unit;
        if (!std::isfinite(scaled) || !(scaled>0.) || scaled/2==0.)
            throw std::invalid_argument("Integration step is not representable relative to the field domain");
        return scaled;
    }
};

struct Irregular_samples {
    std::vector<Point> points;
    std::vector<Vector> directions;
    Box box;
    double largest_vector;

    Irregular_samples(Rows sites,Rows vectors)
        : box(get_box(sites)),largest_vector(0.)
    {
        if (vectors.cols()!=2 || sites.rows()!=vectors.rows() || !vectors.allFinite())
            throw std::invalid_argument("Expected one finite two-dimensional vector for each sample point");
        largest_vector=vectors.cwiseAbs().maxCoeff();
        const double vector_unit=largest_vector==0. ? 1. : largest_vector;
        std::set<Point,K::Less_xy_2> unique;
        points.reserve(sites.rows());
        directions.reserve(sites.rows());
        for (Eigen::Index i=0;i<sites.rows();++i) {
            const Eigen::Vector2d world=sites.row(i);
            const Point p=box.to_local(world);
            if (!unique.insert(p).second)
                throw std::invalid_argument("Irregular sample points coincide or collapse in normalized coordinates");
            const double x=vectors(i,0)/vector_unit, y=vectors(i,1)/vector_unit;
            if ((vectors(i,0)!=0. && std::abs(x)<1.e-100)
                || (vectors(i,1)!=0. && std::abs(y)<1.e-100))
                throw std::invalid_argument("Irregular vector magnitudes cannot share a representable interpolation scale");
            points.push_back(p);
            directions.emplace_back(x,y);
        }
    }

    static Box get_box(Rows sites)
    {
        if (sites.cols()!=2 || sites.rows()<3 || sites.rows()>max_samples || !sites.allFinite())
            throw std::invalid_argument("Expected 3 through 250,000 finite irregular (N,2) sample points");
        const Eigen::Vector2d minimum=sites.colwise().minCoeff(), maximum=sites.colwise().maxCoeff();
        return {minimum,maximum};
    }
};

class Irregular_field : public CGAL::Triangular_field_2<K> {
    using Base=CGAL::Triangular_field_2<K>;
    double step_;

public:
    using Vector_field_2=Irregular_field;

    Irregular_field(const Irregular_samples& samples,double step)
        : Base(samples.points.begin(),samples.points.end(),samples.directions.begin()),step_(step)
    {
        if (m_D_Ttr.dimension()!=2)
            throw std::invalid_argument("Irregular field sample points must not be collinear");
        for (auto f=m_D_Ttr.finite_faces_begin();f!=m_D_Ttr.finite_faces_end();++f) {
            if (!std::isnormal(CGAL::area(f->vertex(0)->point(),f->vertex(1)->point(),f->vertex(2)->point())))
                throw std::invalid_argument("Irregular field contains a numerically degenerate Delaunay triangle");
        }
    }

    double get_integration_step() const { return step_; }

    bool is_in_domain(const Point& p) const
    {
        return std::isfinite(p.x()) && std::isfinite(p.y()) && Base::is_in_domain(p);
    }

    std::pair<Vector,double> get_field(const Point& p) const
    {
        const auto sample=Base::get_field(p);
        // 原生面积重心插值后正常已归一化；对有界输入仍检测恶化的插值。
        const double length=std::hypot(sample.first.x(),sample.first.y());
        if (!std::isfinite(length))
            throw std::runtime_error("Native irregular field interpolation is not finite");
        if (length!=0. && std::abs(length-1.)>1.e-12)
            return {Vector(sample.first.x()/length,sample.first.y()/length),sample.second};
        return sample;
    }

    Point clip_trial(const Point& from,const Point& trial) const
    {
        // 凸包内外二分，只返回原生判定仍在域中的最后一个可表示点。
        Point result=from;
        double lo=0.,hi=1.;
        for (int i=0;i<56;++i) {
            const double t=std::midpoint(lo,hi);
            if (t==lo || t==hi) break;
            const Point p(std::lerp(from.x(),trial.x(),t),std::lerp(from.y(),trial.y(),t));
            if (is_in_domain(p)) {
                result=p;
                lo=t;
            } else hi=t;
        }
        return result;
    }
};

auto trace_irregular(Rows sites,Rows vectors,Rows seeds,double step,int steps,int direction,int method)
{
    const Irregular_samples input(sites,vectors);
    const double native_step=input.box.local_step(step);
    const Irregular_field field(input,native_step);
    return streamline::trace_batch(field,seeds,native_step,steps,direction,method,
                                   [&](const Eigen::Vector2d& p) {return input.box.to_local(p);},
                                   [&](const Point& p) {return input.box.to_world(p);});
}

struct Placement_settings {
    double separation,ratio,step;
    int max_trials,method;

    Placement_settings(const Box& box,double sep,double sat,double h,int n,int chosen)
        : separation(sep/box.unit),ratio(sat),step(box.local_step(h)),max_trials(n),method(chosen)
    {
        // 上游 6.2.1 的边框采样与自适应插点计数转换为 int，事先限制量级和正整数增量。
        if (!std::isfinite(separation) || !(separation>0. && separation<=internal_span)
            || !std::isfinite(ratio) || ratio<1. || ratio>64. || separation*ratio<1.
            || step<internal_span/10'000'000. || step>separation*.5
            || max_trials<1 || max_trials>max_trials_limit || method<0 || method>1)
            throw std::invalid_argument("Invalid native layout scale, separation, saturation or trial budget");
    }
};

template<class Field>
class Bounded_integrator {
    CGAL::Runge_kutta_integrator_2<Field> rk_;
    CGAL::Euler_integrator_2<Field> euler_;
    std::shared_ptr<int> remaining_;
    int method_;
public:
    explicit Bounded_integrator(const Placement_settings& p)
        : rk_(p.step),euler_(p.step),remaining_(std::make_shared<int>(p.max_trials)),method_(p.method)
    {}

    Point operator()(const Point& p,const Field& field,bool forward) const
    {
        if (*remaining_==0)
            throw std::runtime_error("CGAL streamline layout exhausted the integration trial budget");
        --(*remaining_);
        return method_==0 ? rk_(p,field,forward) : euler_(p,field,forward);
    }
};

using Placement=std::tuple<compas::RowMatrixXd,Eigen::VectorXi>;

Placement empty_placement()
{
    return {compas::RowMatrixXd(0,2),Eigen::VectorXi::Zero(1)};
}

template<class Field>
Placement place(const Field& field,const Box& box,const Placement_settings& settings)
{
    using Integrator=Bounded_integrator<Field>;
    const Integrator integrator(settings);
    CGAL::Stream_lines_2<Field,Integrator> layout(field,integrator,settings.separation,settings.ratio);
    std::vector<Point> points;
    std::vector<int> offsets{0};
    for (auto curve=layout.begin();curve!=layout.end();++curve) {
        const auto old=points.size();
        for (auto p=curve->first;p!=curve->second;++p) {
            if (!field.is_in_domain(*p))
                throw std::runtime_error("CGAL streamline layout returned a point outside the field");
            const auto world=box.to_world(*p);
            if (points.size()!=old && world==points.back())
                throw std::runtime_error("Adjacent layout points collapse in float64 world coordinates");
            points.push_back(world);
        }
        // 原生可能为停滞种子返回单独一点；不是折线。
        if (points.size()-old<2) points.resize(old);
        else offsets.push_back(static_cast<int>(points.size()));
    }

    compas::RowMatrixXd output(points.size(),2);
    for (std::size_t i=0;i<points.size();++i) output.row(i)<<points[i].x(),points[i].y();
    Eigen::VectorXi starts(offsets.size());
    for (std::size_t i=0;i<offsets.size();++i) starts(i)=offsets[i];
    return {std::move(output),std::move(starts)};
}

Placement place_regular(Rows vectors,int nx,const Eigen::Vector2d& origin,const Eigen::Vector2d& spacing,
                        double separation,double ratio,double step,int trials,int method)
{
    if (vectors.rows()>max_samples || vectors.size()>2*max_samples)
        throw std::invalid_argument("Native streamline layout accepts at most 250,000 grid nodes");
    const auto extent=streamline::grid_extent(vectors,nx,origin,spacing,step);
    const Box box(origin,origin+extent);
    const Placement_settings settings(box,separation,ratio,step,trials,method);
    if ((vectors.array()==0.).all()) return empty_placement();
    // 下游世界坐标回读用原来元素间距对应的范围，不改变规则场的轴纵横比。
    const streamline::Grid_field<K> field(vectors,nx,box.extent/box.unit,settings.step);
    return place(field,box,settings);
}

Placement place_irregular(Rows sites,Rows vectors,double separation,double ratio,double step,int trials,int method)
{
    const Irregular_samples input(sites,vectors);
    const Placement_settings settings(input.box,separation,ratio,step,trials,method);
    const Irregular_field field(input,settings.step); // 零向量不略过几何输入检查。
    if (input.largest_vector==0.) return empty_placement();
    return place(field,input.box,settings);
}
}

void bind_streamline_modes(nb::module_& m)
{
    m.def("trace_irregular",&trace_irregular);
    m.def("place_regular",&place_regular);
    m.def("place_irregular",&place_irregular);
}
