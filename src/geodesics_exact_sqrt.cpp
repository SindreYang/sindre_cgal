// 显式高成本 CORE 平方根内核；不参与默认 EPICK 曲面路径编译单元。
#include "compas.h"
#include <CGAL/Exact_predicates_exact_constructions_kernel_with_sqrt.h>
#include <CGAL/Surface_mesh_shortest_path.h>
#include <CGAL/boost/graph/helpers.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <type_traits>

namespace {
using K=CGAL::Exact_predicates_exact_constructions_kernel_with_sqrt;
using FT=K::FT;
using Mesh=CGAL::Surface_mesh<K::Point_3>;
using Solver=CGAL::Surface_mesh_shortest_path<CGAL::Surface_mesh_shortest_path_traits<K,Mesh>>;
static_assert(std::is_same_v<FT,CORE::Expr>);
static_assert(CGAL::Algebraic_structure_traits<FT>::Is_exact::value);
static_assert(!std::is_same_v<CGAL::Algebraic_structure_traits<FT>::Sqrt,CGAL::Null_functor>);
constexpr Eigen::Index max_vertices=4096,max_faces=8192,max_sources=64;

auto distances(const compas::RowMatrixXd& v,const compas::RowMatrixXi& f,
               const Eigen::VectorXi& sources,const Eigen::VectorXi& targets) {
    if (v.cols()!=3 || v.rows()<3 || v.rows()>max_vertices || !v.allFinite()
        || f.cols()!=3 || f.rows()<1 || f.rows()>max_faces
        || sources.size()<1 || sources.size()>max_sources || targets.size()>max_vertices)
        throw std::invalid_argument("CORE geodesics require up to 4096 vertices, 8192 faces and 64 source rows");
    const auto span=(v.colwise().maxCoeff()-v.colwise().minCoeff()).eval();
    const double scale=span.maxCoeff();
    if (!span.allFinite() || !(scale>0.))
        throw std::invalid_argument("CORE geodesic coordinate scale is not representable");
    const FT divisor(scale);
    const FT ox(v(0,0)),oy(v(0,1)),oz(v(0,2));
    // 用同一 CORE 数值精确平移和缩放所有输入。上游 saddle 判定仍可能
    // 转 double，统一尺度减少溢出，但不把该判定说成精确。
    Mesh mesh;
    for (Eigen::Index i=0;i<v.rows();++i)
        mesh.add_vertex(K::Point_3((FT(v(i,0))-ox)/divisor,(FT(v(i,1))-oy)/divisor,(FT(v(i,2))-oz)/divisor));
    const auto vertex=[&](int row) {
        if (row<0 || row>=v.rows()) throw std::invalid_argument("CORE geodesic vertex index out of range");
        return Mesh::Vertex_index(row);
    };
    std::vector<int> parent(v.rows());
    std::iota(parent.begin(),parent.end(),0);
    const auto component=[&](int row) {
        while (row!=parent[row]) {
            parent[row]=parent[parent[row]];
            row=parent[row];
        }
        return row;
    };
    for (Eigen::Index i=0;i<f.rows();++i) {
        const auto a=vertex(f(i,0)),b=vertex(f(i,1)),c=vertex(f(i,2));
        if (CGAL::collinear(mesh.point(a),mesh.point(b),mesh.point(c)))
            throw std::invalid_argument("CORE geodesic mesh contains a degenerate triangle");
        if (mesh.add_face(a,b,c)==Mesh::null_face())
            throw std::invalid_argument("Invalid surface topology for CORE geodesics");
        const int rep=component(f(i,0));
        parent[component(f(i,1))]=rep;
        parent[component(f(i,2))]=rep;
    }
    if (!CGAL::is_valid_polygon_mesh(mesh))
        throw std::invalid_argument("Invalid triangular surface for CORE geodesics");
    for (auto p:mesh.vertices())
        if (mesh.is_isolated(p)) throw std::invalid_argument("CORE geodesics do not support isolated vertices");
    using Rows=std::vector<std::pair<int,Eigen::Index>>;
    std::map<int,Rows> query_rows,seed_rows;
    for (Eigen::Index i=0;i<targets.size();++i) {
        (void)vertex(targets(i));
        query_rows[component(targets(i))].emplace_back(targets(i),i);
    }
    std::set<int> seen;
    for (Eigen::Index i=0;i<sources.size();++i) {
        (void)vertex(sources(i));
        if (seen.insert(sources(i)).second)
            seed_rows[component(sources(i))].emplace_back(sources(i),i);
    }
    Eigen::VectorXd result=Eigen::VectorXd::Constant(targets.size(),std::numeric_limits<double>::infinity());
    Eigen::VectorXi ids=Eigen::VectorXi::Constant(targets.size(),-1);
    std::vector<Mesh::Vertex_index> local(v.rows());
    const auto solve=[&](const Mesh& part,const Rows& seeds,const Rows& queries) {
        Solver solver(part);
        for (const auto& [row,ordinal]:seeds) solver.add_source_point(local[row]);
        solver.build_sequence_tree();
        std::map<const void*,int> source_ids;
        auto source=solver.source_points_begin();
        for (const auto& [row,ordinal]:seeds) {
            if (source==solver.source_points_end())
                throw std::runtime_error("Unexpected CGAL CORE source list");
            source_ids.emplace(static_cast<const void*>(&(*source)),static_cast<int>(ordinal));
            ++source;
        }
        for (const auto& [row,i]:queries) {
            const auto hit=solver.shortest_distance_to_source_points(local[row]);
            if (hit.second==solver.source_points_end()) continue;
            const auto ordinal=source_ids.find(static_cast<const void*>(&(*hit.second)));
            if (ordinal==source_ids.end() || hit.first<FT(0))
                throw std::runtime_error("Invalid CGAL CORE distance or source identity");
            const FT world=hit.first*divisor;
            const double rounded=CGAL::to_double(world);
            if (!std::isfinite(rounded) || (world!=FT(0) && rounded==0.))
                throw std::overflow_error("CORE geodesic distance is not representable in float64");
            result(i)=rounded;
            ids(i)=ordinal->second;
        }
    };
    const int first=component(0);
    std::vector<int> components(v.rows());
    for (Eigen::Index i=0;i<v.rows();++i) components[i]=component(static_cast<int>(i));
    if (std::all_of(components.begin(),components.end(),[&](int label){ return label==first; })) {
        if (!query_rows.empty()) {
            for (Eigen::Index i=0;i<v.rows();++i) local[i]=vertex(static_cast<int>(i));
            solve(mesh,seed_rows.at(first),query_rows.at(first));
        }
    } else {
        // 不相连的两片曲面不可能交换最近源。分别建立原生精确传播，
        // 避免不同分量的等距代数事件在同一个 CORE 队列反复比较。
        // 保留精确顶点、世界单位，以及调用方原始源序号；不采用距离近似。
        std::map<int,Mesh> active;
        for (const auto& [label,queries]:query_rows)
            if (seed_rows.count(label)) active.try_emplace(label);
        if (!active.empty()) {
            for (Eigen::Index i=0;i<v.rows();++i) {
                const auto p=active.find(components[i]);
                if (p!=active.end()) local[i]=p->second.add_vertex(mesh.point(vertex(static_cast<int>(i))));
            }
            for (Eigen::Index i=0;i<f.rows();++i) {
                const auto p=active.find(components[f(i,0)]);
                if (p!=active.end() && p->second.add_face(local[f(i,0)],local[f(i,1)],local[f(i,2)])==Mesh::null_face())
                    throw std::runtime_error("CGAL could not preserve an exact surface component");
            }
            for (const auto& [label,part]:active) solve(part,seed_rows.at(label),query_rows.at(label));
        }
    }
    return std::make_tuple(std::move(result),std::move(ids));
}
}

NB_MODULE(_geodesics_exact_sqrt,m) {
    m.def("distances",&distances,nb::call_guard<nb::gil_scoped_release>());
}
