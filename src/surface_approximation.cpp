// CGAL Variational Shape Approximation：L2,1 法向代理、面标签及可选近似网格。
#include "surface_approximation_contract.h"
#include <CGAL/Variational_shape_approximation.h>
#include <CGAL/Surface_mesh_approximation/L2_metric_plane_proxy.h>
#include <type_traits>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <set>
#include <tuple>

namespace surface_approximation {
namespace {
namespace VSA=CGAL::Surface_mesh_approximation;
using Vector=compas::Kernel::Vector_3;
using Point=compas::Kernel::Point_3;
using Index=Eigen::Index;
using VertexMap=Mesh::Property_map<Mesh::Vertex_index,Point>;
using NormalApproximation=CGAL::Variational_shape_approximation<Mesh,VertexMap>;
using PlaneMetric=VSA::L2_metric_plane_proxy<Mesh,VertexMap>;
using PlaneApproximation=CGAL::Variational_shape_approximation<Mesh,VertexMap,PlaneMetric>;

template<class Approximation>
auto run_with_metric(VRef vertices,FRef faces,int max_proxies,int iterations,
         double min_error_drop,int method,bool reconstruct,double subdivision_ratio,bool optimize)
{
    if (max_proxies<1 || max_proxies>(std::max)(Index(1),faces.rows()/3)
        || iterations<1 || iterations>2048 || method<0 || method>1
        || !std::isfinite(min_error_drop) || min_error_drop<0. || min_error_drop>=1.
        || !std::isfinite(subdivision_ratio) || subdivision_ratio<=0.)
        throw std::invalid_argument("Invalid VSA proxy budget, iteration count, method or tolerance");

    Topology topology{};
    auto mesh=validate_input(vertices,faces,topology);
    const Eigen::Vector3d lo=vertices.colwise().minCoeff(),hi=vertices.colwise().maxCoeff(),
                          span=hi-lo,center=lo+span/2;
    const double scale=span.maxCoeff();
    if (!span.allFinite() || !(scale>0.))
        throw std::invalid_argument("VSA vertex extent is not representable");
    // 在共同尺度下运行 VSA，既保护 cross/dot 的数值，又保留代理法向。
    std::set<Point> unique;
    for (auto v : mesh.vertices()) {
        const auto i=v.idx();
        const Eigen::Vector3d p=(vertices.row(i).transpose()-center)/scale;
        const Point point(p.x(),p.y(),p.z());
        if (!unique.insert(point).second)
            throw std::invalid_argument("VSA positions must remain distinct at a common scale");
        mesh.point(v)=point;
    }
    for (auto f : mesh.faces()) {
        const auto h=mesh.halfedge(f);
        const Point& a=mesh.point(mesh.source(h));
        const Point& b=mesh.point(mesh.target(h));
        const Point& c=mesh.point(mesh.target(mesh.next(h)));
        if (!(CGAL::cross_product(b-a,c-a).squared_length()>(std::numeric_limits<double>::min)()))
            throw std::invalid_argument("A VSA triangle is degenerate at the common scale");
    }

    const VertexMap vmap=get(CGAL::vertex_point,mesh);
    typename Approximation::Error_metric metric(mesh,vmap);
    Approximation approx(mesh,vmap,metric);
    approx.initialize_seeds(CGAL::parameters::seeding_method(method==0 ? VSA::HIERARCHICAL : VSA::INCREMENTAL)
        .max_number_of_proxies(static_cast<std::size_t>(max_proxies)).min_error_drop(min_error_drop));
    const double error=approx.run(iterations);
    if (!std::isfinite(error) || error<0.)
        throw std::runtime_error("CGAL VSA returned a nonfinite fitting error");
    const auto count=approx.number_of_proxies();
    if (count<1 || count>static_cast<std::size_t>(max_proxies))
        throw std::runtime_error("CGAL VSA returned an invalid proxy count");

    const auto assign=mesh.add_property_map<Mesh::Face_index,std::size_t>("f:python_vsa").first;
    approx.proxy_map(assign);
    Eigen::VectorXi labels(faces.rows());
    std::vector<std::size_t> sizes(count,0);
    for (auto f : mesh.faces()) {
        const auto id=assign[f];
        if (id>=count) throw std::runtime_error("CGAL VSA returned a face without a valid proxy");
        labels(f.idx())=static_cast<int>(id);
        ++sizes[id];
    }
    std::vector<typename Approximation::Proxy> native;
    approx.proxies(std::back_inserter(native));
    if (native.size()!=count)
        throw std::runtime_error("CGAL VSA returned an inconsistent number of proxies");
    Points normals(count,3);
    bool zero_proxy=false;
    for (std::size_t i=0;i<count;++i) {
        const Vector direction = [&] {
            if constexpr (std::is_same_v<Approximation, PlaneApproximation>)
                return native[i].orthogonal_vector();
            else
                return native[i];
        }();
        Eigen::Vector3d n(direction.x(),direction.y(),direction.z());
        const double length=n.stableNorm();
        if (!std::isfinite(length) || sizes[i]==0)
            throw std::runtime_error("CGAL VSA returned an invalid or unused proxy");
        if constexpr (std::is_same_v<Approximation, PlaneApproximation>) {
            if (!(length>0.))
                throw std::runtime_error("CGAL VSA returned a degenerate plane proxy");
            n/=length;
        }
        zero_proxy=zero_proxy || length==0.;
        normals.row(i)=n;
    }

    Status status=NOT_REQUESTED;
    Points out_v(0,3);
    Faces out_f(0,3);
    if (reconstruct) {
        // 覆盖整个闭壳的单个代理没有可供三角化的代理边界。
        if (zero_proxy || (topology.boundary_loops==0 && count==1)) {
            status=DEGENERATE_PROXIES;
        } else if (!approx.extract_mesh(CGAL::parameters::subdivision_ratio(subdivision_ratio)
                                 .optimize_anchor_location(optimize))) {
            status=CGAL_NON_MANIFOLD;
        } else {
            std::vector<Point> anchors;
            std::vector<typename Approximation::Indexed_triangle> triangles;
            approx.anchor_points(std::back_inserter(anchors));
            approx.indexed_triangles(std::back_inserter(triangles));
            const auto intmax=static_cast<std::size_t>((std::numeric_limits<int>::max)());
            if (anchors.size()>intmax || triangles.size()>intmax)
                throw std::overflow_error("CGAL VSA mesh output exceeds int32 limits");
            out_v.resize(anchors.size(),3);
            out_f.resize(triangles.size(),3);
            for (std::size_t i=0;i<anchors.size();++i) {
                const Eigen::Vector3d x(anchors[i].x(),anchors[i].y(),anchors[i].z());
                out_v.row(i)=x*scale+center;
            }
            for (std::size_t i=0;i<triangles.size();++i)
                for (int j=0;j<3;++j) {
                    if (triangles[i][j]>=anchors.size())
                        throw std::runtime_error("CGAL VSA triangle refers to an invalid anchor");
                    out_f(i,j)=static_cast<int>(triangles[i][j]);
                }
            status=validate_output(out_v,out_f,topology);
            if (status!=READY) {
                out_v.resize(0,3);
                out_f.resize(0,3);
            }
        }
    }
    return std::make_tuple(std::move(labels),std::move(normals),std::move(out_v),std::move(out_f),
                           static_cast<int>(status));
}

auto run(VRef vertices,FRef faces,int max_proxies,int iterations,double min_error_drop,
         int method,bool reconstruct,double subdivision_ratio,bool optimize,int error_metric)
{
    if (error_metric==0)
        return run_with_metric<NormalApproximation>(vertices,faces,max_proxies,iterations,
            min_error_drop,method,reconstruct,subdivision_ratio,optimize);
    if (error_metric==1)
        return run_with_metric<PlaneApproximation>(vertices,faces,max_proxies,iterations,
            min_error_drop,method,reconstruct,subdivision_ratio,optimize);
    throw std::invalid_argument("Invalid VSA error metric");
}
}
}

NB_MODULE(_surface_approximation,m)
{
    m.def("run",&surface_approximation::run,nb::call_guard<nb::gil_scoped_release>());
}
