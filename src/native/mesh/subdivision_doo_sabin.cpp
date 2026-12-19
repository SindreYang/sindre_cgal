// 原生 DQQ Doo-Sabin 细分，保留混合度数的多边形输出和开放边界。
#include "subdivision.h"
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/boost/graph/border.h>
#include <CGAL/boost/graph/helpers.h>
#include <CGAL/boost/graph/iterator.h>
#include <iterator>
#include <limits>
#include <set>

namespace {
using Mesh=compas::Mesh;
using VRef=Eigen::Ref<const compas::RowMatrixXd>;
using Rings=std::vector<std::vector<int>>;
namespace PMP=CGAL::Polygon_mesh_processing;

bool manifold(const Mesh& mesh)
{
    if (!CGAL::is_valid_polygon_mesh(mesh)) return false;
    for (auto v:mesh.vertices()) if (mesh.is_isolated(v)) return false;
    std::vector<Mesh::Halfedge_index> nonmanifold;
    PMP::non_manifold_vertices(mesh,std::back_inserter(nonmanifold));
    return nonmanifold.empty();
}

std::tuple<compas::RowMatrixXd,Rings> doo_sabin(VRef v,const Rings& faces,int steps)
{
    constexpr auto max_index=(std::numeric_limits<int>::max)();
    constexpr std::size_t max_corners=12'000'000;
    if (v.cols()!=3 || !v.allFinite() || v.rows()>max_index || faces.empty() || steps<1 || steps>10)
        throw std::invalid_argument("Expected nonempty finite polygon mesh and one to ten Doo-Sabin steps");
    std::size_t corners=0;
    for (const auto& ring:faces) {
        if (ring.size()<3 || ring.size()>max_corners-corners)
            throw std::invalid_argument("Invalid polygon degree or too many input corners");
        corners+=ring.size();
        std::set<int> seen;
        for (const auto row:ring)
            if (row<0 || row>=v.rows() || !seen.insert(row).second)
                throw std::invalid_argument("Invalid or repeated polygon vertex row");
    }
    auto mesh=compas::ngon_from_vertices_and_faces(v,faces);
    if (mesh.number_of_faces()!=faces.size() || !manifold(mesh))
        throw std::invalid_argument("Doo-Sabin requires an oriented manifold polygon mesh without isolated vertices");
    std::vector<Mesh::Halfedge_index> rings;
    CGAL::extract_boundary_cycles(mesh,std::back_inserter(rings));
    const auto boundary_count=rings.size();
    for (int i=0;i<steps;++i) {
        if (mesh.number_of_edges()>max_corners/8)
            throw std::overflow_error("Doo-Sabin refinement exceeds the native mesh size limit");
        CGAL::Subdivision_method_3::DooSabin_subdivision(mesh,CGAL::parameters::number_of_iterations(1U));
        if (mesh.number_of_faces()==0 || !manifold(mesh))
            throw std::runtime_error("CGAL Doo-Sabin produced invalid polygon topology");
        mesh.collect_garbage();
    }
    rings.clear();
    CGAL::extract_boundary_cycles(mesh,std::back_inserter(rings));
    if (rings.size()!=boundary_count)
        throw std::runtime_error("CGAL Doo-Sabin changed the number of open boundary loops");
    compas::RowMatrixXd out_v(mesh.number_of_vertices(),3);
    Rings out_f;
    out_f.reserve(mesh.number_of_faces());
    for (auto node:mesh.vertices()) {
        const auto& p=mesh.point(node);
        out_v.row(node.idx())<<p.x(),p.y(),p.z();
    }
    if (!out_v.allFinite()) throw std::overflow_error("CGAL Doo-Sabin output coordinates are not finite");
    for (auto face:mesh.faces()) {
        std::vector<int> row;
        for (auto node:CGAL::vertices_around_face(mesh.halfedge(face),mesh))
            row.push_back(static_cast<int>(node.idx()));
        out_f.push_back(std::move(row));
    }
    return {std::move(out_v),std::move(out_f)};
}
}

void bind_doo_sabin(nb::module_& m)
{
    m.def("subd_doo_sabin",&doo_sabin,"vertices"_a,"faces"_a,"num_iterations"_a,
          nb::call_guard<nb::gil_scoped_release>());
}
