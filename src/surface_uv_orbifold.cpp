// CGAL Orbifold 的球面切缝输入、锥点扇区和原始面角输出。
#include "surface_uv_contract.h"
#include "surface_uv_isolated.h"
#include <CGAL/Surface_mesh_parameterization/Orbifold_Tutte_parameterizer_3.h>
#include <CGAL/Surface_mesh_parameterization/orbifold_shortest_path.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <CGAL/boost/graph/Seam_mesh.h>
#include <CGAL/Eigen_solver_traits.h>
#include <Eigen/SparseLU>
#include <boost/property_map/property_map.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <set>
#include <unordered_map>

#if defined(CGAL_SMP_ORBIFOLD_DEBUG) || defined(SEAM_MESH_DEBUG)
#error "The Orbifold wrapper must not enable CGAL debug output or generated files."
#endif

namespace surface_uv {
namespace {
using Ids=Eigen::VectorXi;
using I=compas::RowMatrixXi;
using EdgeMap=Mesh::Property_map<Mesh::Edge_index,bool>;
using VertexMap=Mesh::Property_map<Vertex,bool>;
using View=CGAL::Seam_mesh<Mesh,EdgeMap,VertexMap>;
using SeamHalfedge=View::halfedge_descriptor;
using SeamVertex=View::vertex_descriptor;
using ConeMap=std::unordered_map<SeamVertex,SMP::Cone_type>;
using UVSlots=std::unordered_map<SeamVertex,Point2>;
using IndexSlots=std::unordered_map<SeamVertex,int>;
using DefaultSolver=CGAL::Eigen_solver_traits<Eigen::SparseLU<CGAL::Eigen_sparse_matrix<double>::EigenType>>;

// 同样的 Eigen SparseLU。求解失败直接抛异常，不进入上游打印失败的分支。
struct CheckedSolver : DefaultSolver {
    bool linear_solver(const Matrix& a,const Vector& b,Vector& x,NT& factor) {
        if (!DefaultSolver::linear_solver(a,b,x,factor))
            throw std::runtime_error("CGAL Orbifold linear solve failed");
        return true;
    }
};

// 上游锥点映射按几何位置比较，拒绝不同顶点拥有重叠位置。
Mesh sphere(VRef v,FRef f)
{
    auto mesh=checked_triangle_surface(v,f);
    const auto chi=static_cast<std::ptrdiff_t>(mesh.number_of_vertices())
        -static_cast<std::ptrdiff_t>(mesh.number_of_edges())+static_cast<std::ptrdiff_t>(mesh.number_of_faces());
    auto cm=mesh.add_property_map<Mesh::Face_index,std::size_t>("f:orbifold_component",0).first;
    if (!CGAL::is_closed(mesh) || chi!=2 || PMP::connected_components(mesh,cm)!=1)
        throw std::invalid_argument("Orbifold requires one closed orientable genus-zero triangle surface");
    mesh.remove_property_map(cm);
    if (mesh.number_of_vertices()>1'000'000)
        throw std::invalid_argument("Orbifold vertex limit exceeded");
    const Eigen::Vector3d min=v.colwise().minCoeff().transpose();
    const Eigen::Vector3d span=v.colwise().maxCoeff().transpose()-min;
    const double extent=span.maxCoeff();
    if (!span.allFinite() || !(extent>0.))
        throw std::invalid_argument("Orbifold sphere extent is not representable");
    std::set<compas::Point> unique;
    for (auto vertex:mesh.vertices()) {
        const Eigen::Vector3d p=(v.row(vertex.idx()).transpose()-min)/extent;
        const compas::Point x(p.x(),p.y(),p.z());
        if (!unique.insert(x).second)
            throw std::invalid_argument("Orbifold positions must remain distinct at a common scale");
        mesh.point(vertex)=x;
    }
    for (auto face:mesh.faces()) {
        const auto h=mesh.halfedge(face);
        const auto a=mesh.point(mesh.source(h)), b=mesh.point(mesh.target(h)),
                   c=mesh.point(mesh.target(mesh.next(h)));
        if (!(CGAL::squared_area(a,b,c)>1e-24))
            throw std::invalid_argument("Orbifold contains a numerically degenerate triangle");
    }
    if (PMP::does_self_intersect(mesh))
        throw std::invalid_argument("Orbifold requires a non-intersecting sphere surface");
    return mesh;
}

class OrbifoldChart {
    Mesh base_;
    EdgeMap edges_;
    VertexMap vertices_;
    View seam_;
    SeamHalfedge border_;
    ConeMap cones_;
    IndexSlots slots_;
    I map_, cone_rows_;

    Vertex original(SeamVertex v) const { return base_.target(static_cast<Halfedge>(v)); }

public:
    OrbifoldChart(VRef v,FRef f,const Ids& cones,const Ids& path)
        : base_(sphere(v,f)),
          edges_(base_.add_property_map<Mesh::Edge_index,bool>("e:orbifold_seam",false).first),
          vertices_(base_.add_property_map<Vertex,bool>("v:orbifold_seam",false).first),
          seam_(base_,edges_,vertices_)
    {
        if (cones.size()<3 || cones.size()>4 || path.size()<cones.size() || path.size()>v.rows())
            throw std::invalid_argument("Orbifold requires three or four ordered cones on one simple seam path");

        std::map<int,int> path_position;
        for (Eigen::Index i=0;i<path.size();++i) {
            if (path(i)<0 || path(i)>=v.rows() || !path_position.emplace(path(i),static_cast<int>(i)).second)
                throw std::invalid_argument("Orbifold seam vertices must be unique original mesh indices");
            if (i && !seam_.add_seam(Vertex(path(i-1)),Vertex(path(i))))
                throw std::invalid_argument("Orbifold seam path must follow existing mesh edges");
        }

        if (cones(0)!=path(0) || cones(cones.size()-1)!=path(path.size()-1))
            throw std::invalid_argument("Orbifold seam endpoints must be the first and last cones");
        int previous=-1;
        std::vector<Vertex> native_cones;
        for (Eigen::Index i=0;i<cones.size();++i) {
            const auto pos=path_position.find(cones(i));
            if (pos==path_position.end() || pos->second<=previous)
                throw std::invalid_argument("Orbifold cones must appear in the order of the seam path");
            previous=pos->second;
            native_cones.emplace_back(cones(i));
        }

        if (!CGAL::is_valid_polygon_mesh(seam_) || !CGAL::is_triangle_mesh(seam_))
            throw std::invalid_argument("Invalid Orbifold seam view");
        std::vector<SeamHalfedge> boundaries;
        CGAL::extract_boundary_cycles(seam_,std::back_inserter(boundaries));
        const auto chi=static_cast<std::ptrdiff_t>(num_vertices(seam_))
            -static_cast<std::ptrdiff_t>(num_edges(seam_))+static_cast<std::ptrdiff_t>(num_faces(seam_));
        auto cm=base_.add_property_map<Mesh::Face_index,std::size_t>("f:orbifold_seam_component",0).first;
        if (boundaries.size()!=1 || chi!=1 || PMP::connected_components(seam_,cm)!=1)
            throw std::invalid_argument("Orbifold seam must produce one connected disk");
        border_=boundaries.front();
        base_.remove_property_map(cm);

        // 在调用可能打印诊断的原生定位函数前，验证两端角点唯一、内部
        // 各有两个副本，且遍历的确是同一条且不自交的接缝。
        std::map<int,int> boundary_use,sectors;
        for (auto h:CGAL::halfedges_around_face(border_,seam_)) {
            if (!seam_.has_on_seam(h))
                throw std::invalid_argument("Orbifold disk border contains a non-seam edge");
            ++boundary_use[base_.source(static_cast<Halfedge>(h)).idx()];
            ++boundary_use[base_.target(static_cast<Halfedge>(h)).idx()];
        }
        if (boundary_use.size()!=static_cast<std::size_t>(path.size()))
            throw std::invalid_argument("Orbifold seam border does not match the ordered path");
        for (Eigen::Index i=0;i<path.size();++i) {
            const int count=(i==0 || i+1==path.size()) ? 2 : 4;
            if (boundary_use[path(i)]!=count)
                throw std::invalid_argument("Invalid Orbifold seam endpoint or repeated sector");
        }
        SeamVertex start;
        int slot=0;
        for (auto vertex:vertices(seam_)) {
            slots_.emplace(vertex,slot++);
            const auto id=original(vertex).idx();
            ++sectors[id];
            if (id==static_cast<std::size_t>(cones(0))) start=vertex;
        }
        for (Eigen::Index i=0;i<cones.size();++i) {
            const int count=(i==0 || i+1==cones.size()) ? 1 : 2;
            if (sectors[cones(i)]!=count)
                throw std::invalid_argument("Orbifold cones do not have the expected seam-side multiplicity");
        }
        const auto begin=seam_.halfedge(start);
        if (!seam_.has_on_seam(begin) || !is_border(seam_.opposite(begin),seam_))
            throw std::invalid_argument("Orbifold first cone is not a canonical seam endpoint");
        if (!SMP::locate_cones(seam_,native_cones.begin(),native_cones.end(),cones_)
            || cones_.size()!=2*static_cast<std::size_t>(cones.size())-2)
            throw std::runtime_error("CGAL Orbifold could not locate cone copies on the seam");

        // 每个面角保留原始顶点次序，并共享与锥点映射同一套扇区编号。
        map_.resize(f.rows(),3);
        for (const auto face:base_.faces()) {
            auto h=seam_.halfedge(face);
            std::array<bool,3> matched{false,false,false};
            for (int j=0;j<3;++j) {
                const auto vertex=seam_.target(h);
                const int orig=static_cast<int>(original(vertex).idx());
                int corner=0;
                while (corner<3 && f(face.idx(),corner)!=orig) ++corner;
                if (corner==3 || matched[corner])
                    throw std::runtime_error("Orbifold failed to preserve original face order");
                map_(face.idx(),corner)=slots_.at(vertex);
                matched[corner]=true;
                h=seam_.next(h);
            }
        }
        std::vector<std::array<int,3>> records;
        for (const auto& [vertex,role]:cones_)
            records.push_back({static_cast<int>(original(vertex).idx()),slots_.at(vertex),static_cast<int>(role)});
        std::sort(records.begin(),records.end());
        cone_rows_.resize(records.size(),3);
        for (std::size_t i=0;i<records.size();++i)
            for (int j=0;j<3;++j) cone_rows_(i,j)=records[i][j];
    }

    std::tuple<I,I> mapping() const { return {map_,cone_rows_}; }

    std::tuple<MatD,I,I> parameterize(int shape,int weight)
    {
        using Solver=SMP::Orbifold_Tutte_parameterizer_3<View,CheckedSolver>;
        const auto type=static_cast<SMP::Orbifold_type>(shape);
        Solver solver(type,static_cast<SMP::Weight_type>(weight));
        UVSlots uv;
        const auto nan=std::numeric_limits<double>::quiet_NaN();
        for (const auto& [vertex,row]:slots_) uv.emplace(vertex,Point2(nan,nan));
        const auto status=solver.parameterize(seam_,border_,cones_,boost::make_assoc_property_map(uv),
                                             boost::make_assoc_property_map(slots_));
        if (status!=SMP::OK)
            throw std::runtime_error(std::string("CGAL Orbifold failed: ")+SMP::get_error_message(status));
        MatD chart(slots_.size(),2);
        for (const auto& [vertex,row]:slots_) {
            const auto p=uv.at(vertex);
            chart.row(row)<<p.x(),p.y();
        }
        if (!chart.allFinite())
            throw std::runtime_error("Orbifold returned nonfinite UV coordinates");
        const auto orientation=exact_uv_orientation(map_,chart);
        if (orientation==CGAL::COLLINEAR)
            throw std::runtime_error("Orbifold returned folded or degenerate triangles");
        std::vector<Point2> outline;
        for (auto h:CGAL::halfedges_around_face(border_,seam_)) outline.push_back(uv.at(seam_.source(h)));
        if (!CGAL::is_simple_2(outline.begin(),outline.end(),compas::Kernel{}))
            throw std::runtime_error("Orbifold returned a nonsimple UV boundary");
        if (orientation==CGAL::CLOCKWISE) chart.col(1)*=-1.0;
        MatD corners(3*map_.rows(),2);
        for (Eigen::Index i=0;i<map_.rows();++i)
            for (int j=0;j<3;++j) corners.row(3*i+j)=chart.row(map_(i,j));
        return {std::move(corners),std::move(map_),std::move(cone_rows_)};
    }
};

// 等距最短路由 CGAL/Boost 的原始顺序决定。只重建路径顺序，不重写 Dijkstra。
Ids shortest_path(VRef v,FRef f,const Ids& cones)
{
    if (cones.size()!=3 && cones.size()!=4)
        throw std::invalid_argument("Orbifold shortest seam requires three or four distinct ordered cones");
    std::set<int> unique;
    for (Eigen::Index i=0;i<cones.size();++i)
        if (cones(i)<0 || cones(i)>=v.rows() || !unique.insert(cones(i)).second)
            throw std::invalid_argument("Orbifold shortest seam cone indices must be valid and distinct");
    const auto mesh=sphere(v,f);
    std::vector<int> path{cones(0)};
    std::vector<bool> visited(v.rows(),false);
    visited[cones(0)]=true;
    for (Eigen::Index i=1;i<cones.size();++i) {
        auto cursor=Vertex(cones(i-1));
        const auto target=Vertex(cones(i));
        std::vector<Mesh::Edge_index> backwards;
        // 上游逐对入口输出从目标回溯到起点的边，并在正常早停时写一行 stderr。
        SMP::compute_shortest_paths_between_two_cones(mesh,cursor,target,std::back_inserter(backwards));
        if (backwards.empty() || backwards.size()>=mesh.number_of_vertices())
            throw std::runtime_error("CGAL did not return a valid shortest segment between cones");
        for (auto e=backwards.rbegin();e!=backwards.rend();++e) {
            const auto h=mesh.halfedge(*e);
            const auto a=mesh.source(h), b=mesh.target(h);
            if ((cursor!=a && cursor!=b) || cursor==target)
                throw std::runtime_error("CGAL returned a nonconsecutive shortest segment");
            cursor=cursor==a ? b : a;
            if (visited[cursor.idx()])
                throw std::invalid_argument("Orbifold shortest segments intersect; choose another cone order or supply an explicit seam");
            visited[cursor.idx()]=true;
            path.push_back(static_cast<int>(cursor.idx()));
        }
        if (cursor!=target)
            throw std::runtime_error("CGAL shortest segment did not reach its ordered cone");
    }
    return Eigen::Map<const Ids>(path.data(),path.size());
}

std::tuple<I,I> cone_mapping(VRef v,FRef f,const Ids& cones,const Ids& seam)
{
    return OrbifoldChart(v,f,cones,seam).mapping();
}

std::tuple<MatD,I,I> parameterize_orbifold(VRef v,FRef f,const Ids& cones,const Ids& seam,int shape,int weight)
{
    if (shape<SMP::Square || shape>SMP::Parallelogram || weight<SMP::Cotangent || weight>SMP::Mean_value
        || cones.size()!=(shape==SMP::Parallelogram?4:3))
        throw std::invalid_argument("Orbifold cone count, tile shape or weight is incompatible");
    return OrbifoldChart(v,f,cones,seam).parameterize(shape,weight);
}
} // namespace

void bind_uv_orbifold(nb::module_& m)
{
    m.def("parameterize_orbifold",&parameterize_orbifold);
    m.def("get_orbifold_cone_mapping",&cone_mapping);
    m.def("_get_orbifold_shortest_seam",[](VRef v,FRef f,const Ids& cones) {
        require_single_task_worker();
        nb::gil_scoped_release unlocked;
        return shortest_path(v,f,cones);
    });
}
} // namespace surface_uv
