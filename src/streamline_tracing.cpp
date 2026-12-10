// 有界二维规则网格流线：原生 CGAL Runge–Kutta 步进；不执行自动布局。
#include "compas.h"
#include <CGAL/Runge_kutta_integrator_2.h>
#include <CGAL/Simple_cartesian.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {
using K = CGAL::Simple_cartesian<double>;
using Rows = Eigen::Ref<const compas::RowMatrixXd>;
using Point = K::Point_2;
using Vector = K::Vector_2;

enum State { not_requested, boundary, stagnant, step_limit, near_closed, already_traced };

class Field {
    Rows samples_;
    int nx_;
    Eigen::Vector2d extent_;

public:
    using FT = double;
    using Point_2 = Point;
    using Vector_2 = Vector;
    using Vector_field_2 = Field;

    Field(Rows samples,int nx,Eigen::Vector2d extent)
        : samples_(samples),nx_(nx),extent_(extent) {}

    bool is_in_domain(const Point& p) const
    {
        return p.x()>=0. && p.y()>=0. && p.x()<=extent_.x() && p.y()<=extent_.y();
    }

    std::pair<Vector,double> get_field(const Point& p) const
    {
        const auto ny=samples_.rows();
        const double x=std::clamp(p.x()/extent_.x()*(nx_-1),0.,double(nx_-1));
        const double y=std::clamp(p.y()/extent_.y()*(ny-1),0.,double(ny-1));
        const int i=std::min(int(x),nx_-2);
        const auto j=std::min<Eigen::Index>(Eigen::Index(y),ny-2);
        const Eigen::Index c=2*Eigen::Index(i);
        const auto lerp=[&](Eigen::Index off) {
            return std::lerp(
                std::lerp(samples_(j,c+off),samples_(j,c+2+off),x-i),
                std::lerp(samples_(j+1,c+off),samples_(j+1,c+2+off),x-i),y-j);
        };
        const double vx=lerp(0),vy=lerp(1);
        const double scale=std::max(std::abs(vx),std::abs(vy));
        // 允许真正的停滞点/全零场，不触发上游 Regular_grid 的 0/0 归一化。
        if (scale==0.) return {Vector(0.,0.),1.};
        const double ux=vx/scale,uy=vy/scale,h=std::hypot(ux,uy);
        return {Vector(ux/h,uy/h),1.};
    }

    Point clip_trial(const Point& p,const Point& q) const
    {
        double t=1.;
        if (q.x()<0.) t=std::min(t,p.x()/(p.x()-q.x()));
        if (q.y()<0.) t=std::min(t,p.y()/(p.y()-q.y()));
        if (q.x()>extent_.x()) t=std::min(t,(extent_.x()-p.x())/(q.x()-p.x()));
        if (q.y()>extent_.y()) t=std::min(t,(extent_.y()-p.y())/(q.y()-p.y()));
        return {std::clamp(std::lerp(p.x(),q.x(),t),0.,extent_.x()),
                std::clamp(std::lerp(p.y(),q.y(),t),0.,extent_.y())};
    }
};

using RK = CGAL::Runge_kutta_integrator_2<Field>;

State walk(const Field& field,const RK& integrator,const Point& seed,double step,
           int steps,bool forward,std::vector<Point>& points)
{
    const auto v0=field.get_field(seed).first;
    Point p=seed;
    bool left_seed=false;
    for (int i=0;i<steps;++i) {
        const auto v=field.get_field(p).first;
        if (v==CGAL::NULL_VECTOR) return stagnant;
        const Point q=integrator(p,field,step,v,forward);
        if (!std::isfinite(q.x()) || !std::isfinite(q.y()))
            throw std::overflow_error("Runge-Kutta trial exceeds float64 coordinate range");
        if (!field.is_in_domain(q)) {
            const Point end=field.clip_trial(p,q);
            if (end!=p) points.push_back(end);
            return boundary;
        }
        if (q==p) return stagnant;
        points.push_back(q);

        // 返回种子邻域只是数值闭合判据；不伪造一个连接末端的点。
        const double d=std::hypot(q.x()-seed.x(),q.y()-seed.y());
        if (d/step>2.) left_seed=true;
        if (left_seed && d/step<=0.6) {
            const auto vq=field.get_field(q).first;
            if (v0.x()*vq.x()+v0.y()*vq.y()>0.95) return near_closed;
        }
        p=q;
    }
    return step_limit;
}

auto trace(Rows samples,int nx,Rows seeds,const Eigen::Vector2d& origin,
           const Eigen::Vector2d& spacing,double step,int steps,int direction)
{
    const auto ny=samples.rows();
    if (nx<2 || ny<2 || ny>(std::numeric_limits<int>::max)()
        || samples.cols()!=2*Eigen::Index(nx) || !samples.allFinite()
        || seeds.cols()!=2 || !seeds.allFinite() || !origin.allFinite()
        || !spacing.allFinite() || (spacing.array()<=0.).any()
        || !std::isfinite(step) || step<=0. || steps<1 || direction<1 || direction>3)
        throw std::invalid_argument("Invalid regular field, seed positions, spacing or integration limits");
    const Eigen::Vector2d extent=spacing.cwiseProduct(Eigen::Vector2d(nx-1,ny-1));
    const Eigen::Vector2d upper=origin+extent;
    // 限制试步中加减不溢出；极端尺度可由调用方单位转换。
    if (!upper.allFinite() || !(extent.array()+step).isFinite().all()
        || !((origin+spacing).array()>origin.array()).all()
        || !((upper-spacing).array()<upper.array()).all() || step/2==0.)
        throw std::invalid_argument("Grid coordinates or integration step are not numerically representable");
    const std::int64_t per_seed=1+std::int64_t(steps)*(direction==3 ? 2 : 1);
    if (seeds.rows()>10000000/per_seed)
        throw std::invalid_argument("Worst-case streamline output exceeds 10 million points; reduce seeds or max_steps");

    Field field(samples,nx,extent);
    RK integrator(step);
    std::vector<Point> all, forward, backward;
    Eigen::VectorXi offsets(seeds.rows()+1);
    compas::RowMatrixXi statuses(seeds.rows(),2);
    offsets[0]=0;
    for (Eigen::Index i=0;i<seeds.rows();++i) {
        const Eigen::Vector2d world=seeds.row(i);
        if ((world.array()<origin.array()).any() || (world.array()>upper.array()).any())
            throw std::invalid_argument("A seed lies outside the closed field domain");
        const Eigen::Vector2d local=(world-origin).cwiseMax(0.).cwiseMin(extent);
        const Point seed(local.x(),local.y());
        forward.clear();
        backward.clear();
        const State f=(direction&2) ? walk(field,integrator,seed,step,steps,true,forward) : not_requested;
        State b=not_requested;
        if (direction&1) {
            if (f==near_closed) b=already_traced;
            else b=walk(field,integrator,seed,step,steps,false,backward);
        }
        if (direction==3 && b==near_closed) {
            forward.clear();
            statuses.row(i)<<b,already_traced;
        } else statuses.row(i)<<b,f;

        all.insert(all.end(),backward.rbegin(),backward.rend());
        const auto seed_row=all.size();
        all.push_back(seed);
        all.insert(all.end(),forward.begin(),forward.end());
        offsets[i+1]=static_cast<int>(all.size());
        for (int p=offsets[i];p<offsets[i+1];++p) {
            if (static_cast<std::size_t>(p)==seed_row) all[p]=Point(world.x(),world.y());
            else all[p]=Point(origin.x()+all[p].x(),origin.y()+all[p].y());
            if (p>offsets[i] && all[p]==all[p-1])
                throw std::runtime_error("Two adjacent streamline points collapse in float64 world coordinates");
        }
    }
    compas::RowMatrixXd P(all.size(),2);
    for (std::size_t i=0;i<all.size();++i) P.row(i)<<all[i].x(),all[i].y();
    return std::make_tuple(std::move(P),std::move(offsets),std::move(statuses));
}
}

NB_MODULE(_streamline_tracing,m)
{
    m.def("trace",&trace,"field"_a,"nx"_a,"seeds"_a,"origin"_a,"spacing"_a,
          "step"_a,"max_steps"_a,"direction"_a);
}
