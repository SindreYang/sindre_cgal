// CGAL Variational Shape Approximation：L2,1 法向代理、面标签及可选近似网格。
#include "surface_approximation_contract.h"
#include <CGAL/Variational_shape_approximation.h>
#include <CGAL/Surface_mesh_approximation/L2_metric_plane_proxy.h>
#include <nanobind/stl/optional.h>
#include <type_traits>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iterator>
#include <limits>
#include <optional>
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

// 这些选项扩展原生 CGAL 推进过程，不改变未指定选项时的默认值。
struct Controls {
    const Faces& edits;
    int seed_relaxations;
    bool allow_disconnected;
    double convergence_threshold;
    unsigned convergence_interval;
    double boundary_ratio;
    bool relative_to_chord;
    bool with_dihedral_angle;
    bool optimize_boundary;
    bool pca_plane;
    bool details;
    std::optional<std::uint32_t> random_seed = std::nullopt;
};

template<class Approximation,class Property>
bool neighboring(Mesh& mesh,const Approximation& approx,Property assign,std::size_t a,std::size_t b)
{
    approx.proxy_map(assign);
    for (auto e:mesh.edges()) {
        const auto h=mesh.halfedge(e), paired=mesh.opposite(h);
        if (mesh.is_border(h) || mesh.is_border(paired)) continue;
        const auto first=assign[mesh.face(h)],second=assign[mesh.face(paired)];
        if ((first==a && second==b) || (first==b && second==a)) return true;
    }
    return false;
}

template<class Approximation,class Property>
Points edit_proxies(Mesh& mesh,Approximation& approx,Property assign,const Faces& edits)
{
    const std::size_t limit=(std::max)(std::size_t(1),static_cast<std::size_t>(mesh.number_of_faces())/3);
    Points records(edits.rows(),8);
    for (Index i=0;i<edits.rows();++i) {
        const int op=edits(i,0), a=edits(i,1), b=edits(i,2), c=edits(i,3);
        const auto before=approx.number_of_proxies();
        const auto error_before=approx.compute_total_error();
        const auto rounds=[](int value) {return value>0 && value<=2048;};
        const auto valid_proxy=[&](int id){return id>=0 && std::size_t(id)<before;};
        const auto can_add=[&](int count){return count>0 && before<=limit && std::size_t(count)<=limit-before;};
        double affected=0.;
        int px1=-1,px2=-1;
        switch (op) {
        case 0: // 逐个增加最高误差代理，不丢弃原生分区。
            if (!can_add(a) || !rounds(b)) throw std::invalid_argument("Invalid VSA add count or relaxation iterations");
            affected=approx.add_to_furthest_proxies(a,b);
            break;
        case 1: // 指定相邻代理，较小索引保留。
            if (!valid_proxy(a) || !valid_proxy(b) || a>=b
                || !neighboring(mesh,approx,assign,std::size_t(a),std::size_t(b)))
                throw std::invalid_argument("VSA merge requires adjacent proxy ids in strictly increasing order");
            affected=approx.merge(a,b);
            px1=a; px2=b;
            break;
        case 2: // 在一个已有区域内细分。非成功原生返回不改变外部输入。
            if (!valid_proxy(a) || b<2 || !can_add(b-1) || !rounds(c))
                throw std::invalid_argument("Invalid VSA split proxy, sections or relaxation iterations");
            affected=approx.split(a,b,c) ? b-1 : 0;
            px1=a;
            break;
        case 3:
            if (a<1 || std::size_t(a)>before || !rounds(b) || (c!=0 && c!=1))
                throw std::invalid_argument("Invalid VSA teleport count, relaxation iterations or threshold flag");
            affected=approx.teleport_proxies(a,b,c!=0);
            break;
        case 4:
            if (!can_add(a) || !rounds(b)) throw std::invalid_argument("Invalid VSA diffusion count or relaxation iterations");
            affected=approx.add_proxies_error_diffusion(a);
            if (affected>0.) approx.run(b); // 原生扩散只播种，重拟合后再读取整张面图。
            break;
        case 5: {
            if (a!=0 && a!=1) throw std::invalid_argument("VSA best merge threshold flag must be boolean");
            if (const auto found=approx.find_best_merge(a!=0)) {
                px1=static_cast<int>(found->first);
                px2=static_cast<int>(found->second);
                affected=1.;
            }
            break;
        }
        default:
            throw std::invalid_argument("Unknown VSA edit mode");
        }
        const auto after=approx.number_of_proxies();
        const auto error_after=approx.compute_total_error();
        if (!std::isfinite(error_before) || !std::isfinite(error_after) || error_before<0. || error_after<0.
            || !std::isfinite(affected) || after<1 || after>limit)
            throw std::runtime_error("Invalid CGAL VSA edit result");
        records.row(i)<<op,before,after,error_before,error_after,affected,px1,px2;
    }
    return records;
}

template<class Approximation>
auto run_with_metric(VRef vertices,FRef faces,int max_proxies,int iterations,
         double min_error_drop,int method,bool reconstruct,double subdivision_ratio,bool optimize,
         const Controls& options)
{
    if (max_proxies<1 || max_proxies>(std::max)(Index(1),faces.rows()/3)
        || iterations<1 || iterations>2048 || method<0 || method>2
        || ((method==2) != options.random_seed.has_value())
        || !std::isfinite(min_error_drop) || min_error_drop<0. || min_error_drop>=1.
        || !std::isfinite(subdivision_ratio) || subdivision_ratio<=0.
        || !std::isfinite(options.boundary_ratio) || options.boundary_ratio<=0.
        || options.seed_relaxations<1 || options.seed_relaxations>2048
        || options.edits.cols()!=4 || options.edits.rows()>2048
        || !std::isfinite(options.convergence_threshold) || options.convergence_threshold<0.
        || options.convergence_threshold>=1. || options.convergence_interval<1
        || (options.convergence_threshold>0. && (unsigned(iterations)%options.convergence_interval)!=0))
        throw std::invalid_argument("Invalid VSA proxy budget, iteration count, method or tolerance");

    Topology topology{};
    auto mesh=validate_input(vertices,faces,topology,options.allow_disconnected);
    if (static_cast<std::size_t>(max_proxies)<topology.signature.size())
        throw std::invalid_argument("VSA proxy budget must cover the connected components");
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
    const auto seeding = method==0 ? VSA::HIERARCHICAL : method==1 ? VSA::INCREMENTAL : VSA::RANDOM;
    // CGAL 6.2.1 的 VSA RANDOM 使用同一 C 运行库的 rand()。
    // 只有经过 run_options 的一次性工作进程检查，才会进入这条分支。
    if (options.random_seed) {
        static_assert(std::numeric_limits<unsigned int>::digits >= 32);
        std::srand(static_cast<unsigned int>(*options.random_seed));
    }
    approx.initialize_seeds(CGAL::parameters::seeding_method(seeding)
        .max_number_of_proxies(static_cast<std::size_t>(max_proxies)).min_error_drop(min_error_drop)
        .number_of_relaxations(static_cast<std::size_t>(options.seed_relaxations)));
    bool converged=false;
    if (options.convergence_threshold==0.) approx.run(iterations);
    else converged=approx.run_to_convergence(options.convergence_threshold,iterations,options.convergence_interval);
    if (approx.number_of_proxies()<1 || approx.number_of_proxies()>static_cast<std::size_t>(max_proxies))
        throw std::runtime_error("CGAL VSA returned an invalid initial proxy count");

    const auto assign=mesh.add_property_map<Mesh::Face_index,std::size_t>("f:python_vsa").first;
    auto records=edit_proxies(mesh,approx,assign,options.edits);
    const double error=approx.compute_total_error();
    if (!std::isfinite(error) || error<0.)
        throw std::runtime_error("CGAL VSA returned a nonfinite fitting error");
    const auto count=approx.number_of_proxies();
    approx.proxy_map(assign);
    Eigen::VectorXi labels(faces.rows());
    std::vector<std::size_t> sizes(count,0);
    std::vector<std::size_t> owning_component(count,std::size_t(-1));
    std::vector<std::size_t> number_of_components(topology.component_loops.size(),0);
    for (auto f : mesh.faces()) {
        const auto id=assign[f];
        if (id>=count) throw std::runtime_error("CGAL VSA returned a face without a valid proxy");
        labels(f.idx())=static_cast<int>(id);
        ++sizes[id];
        const auto cc=topology.face_components[f.idx()];
        if (owning_component[id]==std::size_t(-1)) {
            owning_component[id]=cc;
            ++number_of_components[cc];
        } else if (owning_component[id]!=cc) {
            throw std::runtime_error("CGAL VSA candidate proxy crosses disconnected components");
        }
    }
    std::vector<typename Approximation::Proxy> native;
    approx.proxies(std::back_inserter(native));
    if (native.size()!=count)
        throw std::runtime_error("CGAL VSA returned an inconsistent number of proxies");
    Points normals(count,3), planes(0,4);
    if constexpr (std::is_same_v<Approximation,PlaneApproximation>)
        if (options.details) planes.resize(count,4);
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
            if (planes.rows()) {
                const long double d=static_cast<long double>(native[i].d())*scale/length
                    -n.cast<long double>().dot(center.cast<long double>());
                if (!std::isfinite(d) || std::abs(d)>(std::numeric_limits<double>::max)())
                    throw std::overflow_error("VSA proxy plane is not representable in input coordinates");
                planes.row(i)<<n.x(),n.y(),n.z(),static_cast<double>(d);
            }
        }
        zero_proxy=zero_proxy || length==0.;
        normals.row(i)=n;
    }

    Status status=NOT_REQUESTED;
    Points out_v(0,3);
    Faces out_f(0,3);
    if (reconstruct) {
        // 覆盖整个闭壳的单个代理没有可供三角化的代理边界。
        bool no_boundary=false;
        for (std::size_t i=0;i<topology.component_loops.size();++i)
            no_boundary|=topology.component_loops[i]==0 && number_of_components[i]==1;
        if (zero_proxy || no_boundary) {
            status=DEGENERATE_PROXIES;
        } else if (!approx.extract_mesh(CGAL::parameters::subdivision_ratio(subdivision_ratio)
                                 .boundary_subdivision_ratio(options.boundary_ratio)
                                 .relative_to_chord(options.relative_to_chord)
                                 .with_dihedral_angle(options.with_dihedral_angle)
                                 .optimize_anchor_location(optimize)
                                 .optimize_boundary_anchor_location(options.optimize_boundary)
                                 .pca_plane(options.pca_plane))) {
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
                           static_cast<int>(status),error,std::move(planes),converged,std::move(records));
}

auto run_advanced(VRef vertices,FRef faces,int max_proxies,int iterations,double min_error_drop,
         int method,bool reconstruct,double subdivision_ratio,bool optimize,int error_metric,
         const Controls& options)
{
    if (error_metric==0)
        return run_with_metric<NormalApproximation>(vertices,faces,max_proxies,iterations,
            min_error_drop,method,reconstruct,subdivision_ratio,optimize,options);
    if (error_metric==1)
        return run_with_metric<PlaneApproximation>(vertices,faces,max_proxies,iterations,
            min_error_drop,method,reconstruct,subdivision_ratio,optimize,options);
    throw std::invalid_argument("Invalid VSA error metric");
}

auto run(VRef v,FRef f,int max_proxies,int iterations,double min_error_drop,int method,
         bool reconstruct,double ratio,bool optimize,int error_metric)
{
    const Faces edits(0,4);
    const Controls options{edits,5,false,0.,1,ratio,false,false,optimize,false,false};
    auto [labels,normals,out_v,out_f,status,error,planes,converged,records]
        =run_advanced(v,f,max_proxies,iterations,min_error_drop,method,reconstruct,ratio,optimize,error_metric,options);
    return std::make_tuple(std::move(labels),std::move(normals),std::move(out_v),std::move(out_f),status);
}

auto run_options(VRef v,FRef f,int max_proxies,int iterations,double min_error_drop,int method,
                 bool reconstruct,double subdivision_ratio,bool optimize,int error_metric,const Faces& edits,
                 int seed_relaxations,bool allow_disconnected,double convergence_threshold,unsigned convergence_interval,
                 double boundary_ratio,bool relative_to_chord,bool with_dihedral_angle,
                 bool optimize_boundary,bool pca_plane,bool details,std::optional<std::uint32_t> random_seed)
{
    if ((method==2) != random_seed.has_value())
        throw std::invalid_argument("VSA RANDOM requires a seed and accepts it only in random mode");
    if (random_seed &&
        !nb::cast<bool>(nb::module_::import_("sindre_cgal.isolation").attr("_is_single_task_worker")()))
        throw std::runtime_error("VSA RANDOM must run in a fresh single-task worker");
    if (!optimize && optimize_boundary)
        throw std::invalid_argument("Boundary anchor optimization requires anchor optimization");
    const Controls options{edits,seed_relaxations,allow_disconnected,convergence_threshold,convergence_interval,
        boundary_ratio,relative_to_chord,with_dihedral_angle,optimize_boundary,pca_plane,details,random_seed};
    const nb::gil_scoped_release release;
    return run_advanced(v,f,max_proxies,iterations,min_error_drop,method,reconstruct,subdivision_ratio,optimize,error_metric,options);
}
}
}

NB_MODULE(_surface_approximation,m)
{
    m.def("run",&surface_approximation::run,nb::call_guard<nb::gil_scoped_release>());
    m.def("run_options", &surface_approximation::run_options,
          "vertices"_a, "faces"_a, "max_proxies"_a, "iterations"_a, "min_error_drop"_a,
          "method"_a, "reconstruct"_a, "subdivision_ratio"_a, "optimize"_a, "error_metric"_a,
          "edits"_a, "seed_relaxations"_a, "allow_disconnected"_a, "convergence_threshold"_a,
          "convergence_interval"_a, "boundary_ratio"_a, "relative_to_chord"_a, "with_dihedral_angle"_a,
          "optimize_boundary"_a, "pca_plane"_a, "details"_a, "random_seed"_a=nb::none());
}
