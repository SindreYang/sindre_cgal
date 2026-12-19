// 球面包络由原生 CGAL 圆锥投影计算，不把球面或锥曲线三角化。
#include "compas.h"
#include "core_binary_rational.h"
#include <CGAL/Arr_conic_traits_2.h>
#include <CGAL/Arr_walk_along_line_point_location.h>
#include <CGAL/Cartesian.h>
#include <CGAL/Env_sphere_traits_3.h>
#include <CGAL/Env_surface_data_traits_3.h>
#include <CGAL/envelope_3.h>
#include <algorithm>
#include <array>
#include <limits>
#include <map>
#include <set>
#include <tuple>
#include <variant>
#include <vector>

namespace {
using Nt=core_number::Traits;
using Rat=Nt::Rational;
using Exact=Nt::Algebraic;
using K=CGAL::Cartesian<Rat>;
using Alg=CGAL::Cartesian<Exact>;
using Conic=CGAL::Arr_conic_traits_2<K,Alg,Nt>;
using Base=CGAL::Env_sphere_traits_3<Conic>;
using Traits=CGAL::Env_surface_data_traits_3<Base,int>;
using Diagram=CGAL::Envelope_diagram_2<Traits>;
using Point=Traits::Point_2;
using Sphere=Base::Surface_3;
using Matrix=compas::RowMatrixXd;
using Ints=compas::RowMatrixXi;
using Rows=Eigen::Ref<const Matrix>;
using core_number::binary_rational;
constexpr int limit=(std::numeric_limits<int>::max)();
const double nan_value=std::numeric_limits<double>::quiet_NaN();

double finite(const Exact& x)
{
    const double d=CGAL::to_double(x);
    if (!std::isfinite(d)) throw std::overflow_error("Sphere envelope value exceeds float64 range");
    return d;
}

struct CSR {
    std::vector<int> offsets{0},ids;
    void append(std::vector<int>& values)
    {
        std::sort(values.begin(),values.end());
        values.erase(std::unique(values.begin(),values.end()),values.end());
        if (values.size()>static_cast<std::size_t>(limit)-ids.size())
            throw std::overflow_error("Sphere envelope references exceed int32 indices");
        ids.insert(ids.end(),values.begin(),values.end());
        offsets.push_back(static_cast<int>(ids.size()));
    }

    static Eigen::VectorXi array(const std::vector<int>& v)
    {
        Eigen::VectorXi res(v.size());
        std::copy(v.begin(),v.end(),res.data());
        return res;
    }
};

class SphereEnvelope3 {
    Diagram diagram_;
    std::vector<Sphere> spheres_;
    std::vector<std::vector<int>> source_;
    bool upper_;

    template<class Feature>
    int labels(const Feature& feature,std::vector<int>& ids) const
    {
        int winner=-1;
        for (auto surface=feature.surfaces_begin();surface!=feature.surfaces_end();++surface) {
            const int i=surface->data();
            if (winner<0) winner=i;
            const auto& originals=source_.at(i);
            ids.insert(ids.end(),originals.begin(),originals.end());
        }
        return winner;
    }

    double height(int sphere_id,const Rat& x,const Rat& y) const
    {
        const auto& s=spheres_.at(sphere_id);
        const auto& c=s.center();
        const Rat dx=x-c.x(),dy=y-c.y(),radicand=s.squared_radius()-dx*dx-dy*dy;
        if (radicand<0) throw std::runtime_error("Native sphere source does not cover the query");
        const Exact z=Exact(c.z())-Nt().sqrt(Exact(radicand));
        return finite(upper_ ? -z : z);
    }

public:
    SphereEnvelope3(Rows spheres,bool upper) : upper_(upper)
    {
        if (spheres.cols()!=4 || spheres.rows()>limit || !spheres.allFinite())
            throw std::invalid_argument("Expected finite Nx4 sphere centers and positive radii");
        std::map<std::array<Rat,4>,int> groups;
        std::vector<Traits::Surface_3> surfaces;
        surfaces.reserve(spheres.rows());
        for (Eigen::Index i=0;i<spheres.rows();++i) {
            if (spheres(i,3)<=0) throw std::invalid_argument("Sphere radius must be positive");
            // v6.2.1 球面 traits 的点比较优化固定为下半球；镜像是上包络的精确等价。
            const std::array<Rat,4> sphere{{binary_rational(spheres(i,0)),binary_rational(spheres(i,1)),
                binary_rational(upper ? -spheres(i,2) : spheres(i,2)),binary_rational(spheres(i,3))}};
            const auto [it,inserted]=groups.emplace(sphere,static_cast<int>(spheres_.size()));
            const int id=it->second;
            if (inserted) {
                spheres_.emplace_back(K::Point_3(sphere[0],sphere[1],sphere[2]),sphere[3]*sphere[3]);
                source_.emplace_back();
                surfaces.emplace_back(spheres_.back(),id);
            }
            source_[id].push_back(static_cast<int>(i));
        }
        if (!surfaces.empty()) CGAL::lower_envelope_3(surfaces.begin(),surfaces.end(),diagram_);
    }

    auto evaluate(Rows xy) const
    {
        if (xy.cols()!=2 || xy.rows()>limit || !xy.allFinite())
            throw std::invalid_argument("Expected finite Nx2 sphere envelope queries");
        CGAL::Arr_walk_along_line_point_location<Diagram> locate(diagram_);
        Eigen::VectorXd z=Eigen::VectorXd::Constant(xy.rows(),nan_value);
        Eigen::VectorXi dimensions=Eigen::VectorXi::Constant(xy.rows(),-1);
        CSR owners;
        for (Eigen::Index i=0;i<xy.rows();++i) {
            const Rat x=binary_rational(xy(i,0)),y=binary_rational(xy(i,1));
            const auto q=locate.locate(Point(Exact(x),Exact(y)));
            std::vector<int> sources;
            const auto [kind,winner]=std::visit([&](auto h) {
                using H=decltype(h);
                const int dim=std::is_same_v<H,Diagram::Face_const_handle> ? 2 :
                    std::is_same_v<H,Diagram::Halfedge_const_handle> ? 1 : 0;
                return std::make_pair(dim,labels(*h,sources));
            },q);
            if (winner>=0) {
                dimensions[i]=kind;
                z[i]=height(winner,x,y);
            }
            owners.append(sources);
        }
        return std::make_tuple(std::move(z),std::move(dimensions),CSR::array(owners.offsets),CSR::array(owners.ids));
    }

    auto projection() const
    {
        if (diagram_.number_of_vertices()>limit || diagram_.number_of_edges()>limit ||
            diagram_.number_of_faces()>limit)
            throw std::overflow_error("Sphere envelope topology exceeds int32 indices");
        Matrix vertices(diagram_.number_of_vertices(),2),coefficients(diagram_.number_of_edges(),6);
        Ints edges(diagram_.number_of_edges(),4);
        Eigen::VectorXi degree(diagram_.number_of_edges()),branch(diagram_.number_of_edges());
        std::map<const void*,int> vid,fid;
        std::set<std::array<double,2>> seen;
        std::vector<int> tmp;
        CSR vs,es,fs;
        for (auto v=diagram_.vertices_begin();v!=diagram_.vertices_end();++v) {
            const int i=static_cast<int>(vid.size());
            vid.emplace(std::addressof(*v),i);
            const std::array<double,2> xy{{finite(v->point().x()),finite(v->point().y())}};
            if (!seen.insert(xy).second)
                throw std::overflow_error("Distinct conic diagram vertices coincide at float64 precision");
            vertices.row(i)<<xy[0],xy[1];
            tmp.clear();
            labels(*v,tmp);
            vs.append(tmp);
        }
        auto record_face=[&](auto f) {
            fid.emplace(std::addressof(*f),static_cast<int>(fid.size()));
            tmp.clear();
            labels(*f,tmp);
            fs.append(tmp);
        };
        // Envelope_diagram_2 的公开拓扑提供无界面迭代器；圆盘投影只应有一个。
        for (auto f=diagram_.unbounded_faces_begin();f!=diagram_.unbounded_faces_end();++f)
            record_face(f);
        if (fid.size()!=1) throw std::logic_error("Expected one unbounded spherical envelope face");
        for (auto f=diagram_.faces_begin();f!=diagram_.faces_end();++f)
            if (!f->is_unbounded()) record_face(f);
        Eigen::Index i=0;
        for (auto e=diagram_.edges_begin();e!=diagram_.edges_end();++e,++i) {
            edges.row(i)<<vid.at(std::addressof(*e->source())),vid.at(std::addressof(*e->target())),
                fid.at(std::addressof(*e->face())),fid.at(std::addressof(*e->twin()->face()));
            tmp.clear();
            labels(*e,tmp);
            es.append(tmp);
            const auto& c=e->curve();
            branch[i]=0;
            if (c.orientation()==CGAL::COLLINEAR ||
                c.degree_mask()==Conic::X_monotone_curve_2::degree_1_mask()) {
                degree[i]=1;
                coefficients.row(i).setConstant(nan_value);
                continue;
            }
            degree[i]=2;
            const std::array<Exact,6> q{{c.alg_r(),c.alg_s(),c.alg_t(),c.alg_u(),c.alg_v(),c.alg_w()}};
            Exact scale=0;
            for (const auto& entry:q) {
                const Exact magnitude=entry<0 ? -entry : entry;
                if (magnitude>scale) scale=magnitude;
            }
            if (scale==0) throw std::runtime_error("Native conic has zero coefficients");
            for (int j=0;j<6;++j) {
                const auto value=finite(q[j]/scale);
                if (value==0 && q[j]!=0) throw std::overflow_error("Conic coefficient collapses in float64");
                coefficients(i,j)=value;
            }
            if (q[1]!=0 && !c.is_vertical()) {
                const auto x=(c.left().x()+c.right().x())/2;
                const auto mid=diagram_.geometry_traits()->point_at_x(c,Point(x,Exact(0)));
                const Exact sign=(2*q[1]*mid.y()+q[2]*x+q[4])*q[1];
                branch[i]=sign>0 ? 1 : sign<0 ? -1 : 0;
            }
        }
        return std::make_tuple(std::move(vertices),std::move(edges),std::move(degree),std::move(branch),
            std::move(coefficients),CSR::array(vs.offsets),CSR::array(vs.ids),
            CSR::array(es.offsets),CSR::array(es.ids),CSR::array(fs.offsets),CSR::array(fs.ids));
    }
};
}

NB_MODULE(_sphere_envelope_3,m)
{
    nb::class_<SphereEnvelope3>(m,"SphereEnvelope3")
        .def(nb::init<Rows,bool>(),"spheres"_a,"upper"_a)
        .def("evaluate",&SphereEnvelope3::evaluate,"xy"_a)
        .def("get_projected_geometry",&SphereEnvelope3::projection);
}
