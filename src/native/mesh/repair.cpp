// CGAL 三角面集合自相交检测及精确切分。
#include "repair_soup.h"
#include "checked_mesh_query.h"
#include <CGAL/Polygon_mesh_processing/stitch_borders.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <CGAL/Polygon_mesh_processing/autorefinement.h>
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/Polygon_mesh_processing/repair_degeneracies.h>
#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <utility>

namespace PMP = CGAL::Polygon_mesh_processing;
namespace {
using sindre_repair::read_soup;

// 返回原始输入面索引；退化面按 CGAL 约定报告为 (i,i)。
compas::RowMatrixXi get_pairs(
    Eigen::Ref<const compas::RowMatrixXd> v,
    Eigen::Ref<const compas::RowMatrixXi> f)
{
    auto [points, triangles] = read_soup(v,f);
    std::vector<std::pair<std::size_t,std::size_t>> pairs;
    if (!triangles.empty())
        PMP::triangle_soup_self_intersections(points, triangles, std::back_inserter(pairs));
    for (auto& p : pairs)
        if (p.first > p.second) std::swap(p.first,p.second);
    std::sort(pairs.begin(),pairs.end());
    pairs.erase(std::unique(pairs.begin(),pairs.end()),pairs.end());
    compas::RowMatrixXi result(pairs.size(),2);
    for (std::size_t i=0;i<pairs.size();++i) {
        result(i,0)=static_cast<int>(pairs[i].first);
        result(i,1)=static_cast<int>(pairs[i].second);
    }
    return result;
}

// 仅检测，避免分配全部相交对。
bool has_pairs(
    Eigen::Ref<const compas::RowMatrixXd> v,
    Eigen::Ref<const compas::RowMatrixXi> f)
{
    auto [points,triangles]=read_soup(v,f);
    return !triangles.empty() && PMP::does_triangle_soup_self_intersect(points,triangles);
}

// 精确切分并迭代舍入；失败时拒绝输出，不保证流形或水密。
std::tuple<compas::RowMatrixXd,compas::RowMatrixXi> refine(
    Eigen::Ref<const compas::RowMatrixXd> v,
    Eigen::Ref<const compas::RowMatrixXi> f,
    unsigned int iterations, unsigned int grid_size)
{
    if (iterations == 0 || grid_size == 0 || grid_size >= 52)
        throw std::invalid_argument("iterations must be positive; grid_size must be 1..51");
    auto [points,triangles]=read_soup(v,f);
    if (triangles.empty())
        return {compas::RowMatrixXd(v),compas::RowMatrixXi(f)};
    // CGAL 6.2.1 内部用 int 常量调用 std::min；上面已校验转换范围。
    const bool success=PMP::autorefine_triangle_soup(
        points,triangles,CGAL::parameters::apply_iterative_snap_rounding(true)
        .number_of_iterations(iterations).snap_grid_size(static_cast<int>(grid_size)));
    if (!success || triangles.empty() || PMP::does_triangle_soup_self_intersect(points,triangles))
        throw std::runtime_error("CGAL autorefinement did not produce a nonempty intersection-free soup");
    if (points.size()>static_cast<std::size_t>(std::numeric_limits<int>::max()) ||
        triangles.size()>static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::overflow_error("Output exceeds int32 mesh indexing");
    compas::RowMatrixXd out_v(points.size(),3);
    compas::RowMatrixXi out_f(triangles.size(),3);
    for (std::size_t i=0;i<points.size();++i) {
        out_v(i,0)=CGAL::to_double(points[i].x());
        out_v(i,1)=CGAL::to_double(points[i].y());
        out_v(i,2)=CGAL::to_double(points[i].z());
    }
    if (!out_v.allFinite()) throw std::runtime_error("Nonfinite output");
    for (std::size_t i=0;i<triangles.size();++i)
        for (int j=0;j<3;++j) {
            if (triangles[i][j] >= points.size())
                throw std::runtime_error("CGAL returned an invalid face index");
            out_f(i,j)=static_cast<int>(triangles[i][j]);
        }
    return {std::move(out_v),std::move(out_f)};
}
using VRef = Eigen::Ref<const compas::RowMatrixXd>;
using FRef = Eigen::Ref<const compas::RowMatrixXi>;

// 面行映射在任何拓扑修改之前建立；不通过 soup 清理或面排序。
std::tuple<compas::RowMatrixXd,compas::RowMatrixXi,bool> repair_almost(
    VRef v, FRef f, FRef selection, bool all_faces, double cap, double needle,
    double max_collapse, double max_flip_height)
{
    if (!std::isfinite(cap) || cap < -1 || cap > 0 ||
        !std::isfinite(needle) || needle < 1 || !std::isfinite(needle * needle) ||
        !std::isfinite(max_collapse) || max_collapse < 0 ||
        !std::isfinite(max_flip_height) || max_flip_height < 0 ||
        !std::isfinite(max_flip_height * max_flip_height))
        throw std::invalid_argument("Invalid cap, needle, collapse length or flip height threshold");
    const auto limit = (std::numeric_limits<int>::max)();
    if (v.cols() != 3 || f.cols() != 3 || !v.allFinite() ||
        v.rows() > limit || f.rows() > limit)
        throw std::invalid_argument("Expected finite vertices and int32 triangles");
    compas::Mesh mesh;
    std::vector<compas::Mesh::Vertex_index> vertices;
    std::vector<compas::Mesh::Face_index> faces, selected;
    vertices.reserve(v.rows());
    faces.reserve(f.rows());
    for (Eigen::Index i = 0; i < v.rows(); ++i)
        vertices.push_back(mesh.add_vertex(compas::Point(v(i,0),v(i,1),v(i,2))));
    for (Eigen::Index i = 0; i < f.rows(); ++i) {
        if ((f.row(i).array() < 0).any() || (f.row(i).array() >= v.rows()).any())
            throw std::invalid_argument("Face index out of range");
        const auto a = vertices[f(i,0)], b = vertices[f(i,1)], c = vertices[f(i,2)];
        if (CGAL::collinear(mesh.point(a),mesh.point(b),mesh.point(c)))
            throw std::invalid_argument("Exact degenerate triangles are not supported");
        const auto face = mesh.add_face(a,b,c);
        if (face == compas::Mesh::null_face())
            throw std::invalid_argument("Invalid oriented manifold mesh: face insertion rejected");
        faces.push_back(face);
    }
    std::vector<compas::Mesh::Halfedge_index> non_manifold;
    PMP::non_manifold_vertices(mesh,std::back_inserter(non_manifold));
    if (!non_manifold.empty())
        throw std::invalid_argument("Mesh has a nonmanifold vertex");
    if (selection.cols() != 1 || selection.rows() > f.rows() ||
        (all_faces && selection.rows() != 0))
        throw std::invalid_argument("Invalid face selection");
    if (!all_faces) {
        std::vector<bool> seen(faces.size(),false);
        selected.reserve(selection.rows());
        for (Eigen::Index i = 0; i < selection.rows(); ++i) {
            const int idx = selection(i,0);
            if (idx < 0 || idx >= f.rows() || seen[idx])
                throw std::invalid_argument("Face selection must contain unique original face rows");
            seen[idx] = true;
            selected.push_back(faces[idx]);
        }
    }
    const auto& seeds = all_faces ? faces : selected;
    if (seeds.empty())
        return {compas::RowMatrixXd(v),compas::RowMatrixXi(f),true};
    const bool complete = PMP::remove_almost_degenerate_faces(
        seeds,mesh,CGAL::parameters::cap_threshold(cap).needle_threshold(needle)
            .collapse_length_threshold(max_collapse).flip_triangle_height_threshold(max_flip_height));
    mesh.collect_garbage();
    auto [out_v,out_f] = compas::mesh_to_vertices_and_faces(mesh);
    return {std::move(out_v),std::move(out_f),complete};
}

std::tuple<compas::RowMatrixXd,compas::RowMatrixXi,std::size_t>
stitch_border_pairs(VRef v, FRef f, FRef pairs)
{
    using Mesh = compas::Mesh;
    if (pairs.cols()!=4 || pairs.rows()>v.rows()/4)
        throw std::invalid_argument("Expected vertex-disjoint directed border edge pairs");
    auto mesh=mesh_query::make_query_mesh(v,f);
    std::vector<Mesh::Halfedge_index> non_manifold;
    PMP::non_manifold_vertices(mesh,std::back_inserter(non_manifold));
    if (!non_manifold.empty())
        throw std::invalid_argument("Mesh has a nonmanifold vertex");
    if (pairs.rows()==0)
        return {compas::RowMatrixXd(v),compas::RowMatrixXi(f),0};
    std::vector<bool> seen(v.rows(),false);
    std::vector<std::pair<Mesh::Halfedge_index,Mesh::Halfedge_index>> selected;
    selected.reserve(pairs.rows());
    const auto border=[&](int from,int to) {
        const auto h=mesh.halfedge(Mesh::Vertex_index(from),Mesh::Vertex_index(to));
        if (h==Mesh::null_halfedge() || !mesh.is_border(h) || mesh.is_border(mesh.opposite(h)))
            throw std::invalid_argument("Selected edge must be a directed border halfedge");
        return h;
    };
    for (Eigen::Index i=0;i<pairs.rows();++i) {
        for (Eigen::Index k=0;k<4;++k) {
            const int id=pairs(i,k);
            if (id<0 || id>=v.rows())
                throw std::invalid_argument("Border endpoint index out of range");
            if (seen[id])
                throw std::invalid_argument("Border edge pairs must have disjoint vertex rows");
            seen[id]=true;
        }
        const auto a=border(pairs(i,0),pairs(i,1)),b=border(pairs(i,2),pairs(i,3));
        if (mesh.point(mesh.source(a))!=mesh.point(mesh.target(b)) ||
            mesh.point(mesh.target(a))!=mesh.point(mesh.source(b)))
            throw std::invalid_argument("Border endpoint positions must match exactly in opposite order");
        selected.emplace_back(a,b);
    }
    const auto stitched=PMP::stitch_borders(mesh,selected);
    if (mesh.number_of_faces()!=static_cast<std::size_t>(f.rows()) ||
        !CGAL::is_valid_polygon_mesh(mesh) || !CGAL::is_triangle_mesh(mesh))
        throw std::runtime_error("Stitching did not preserve a valid triangle mesh");
    PMP::non_manifold_vertices(mesh,std::back_inserter(non_manifold));
    if (!non_manifold.empty())
        throw std::runtime_error("Stitching created a nonmanifold vertex");
    mesh.collect_garbage();
    auto [out_v,out_f]=compas::mesh_to_vertices_and_faces(mesh);
    return {std::move(out_v),std::move(out_f),stitched};
}

}

void bind_repair_soup_modes(nb::module_& m);
void bind_repair_topology_modes(nb::module_& m);
void bind_repair_orientation_modes(nb::module_& m);

NB_MODULE(_repair,m) {
    bind_repair_soup_modes(m);
    bind_repair_topology_modes(m);
    bind_repair_orientation_modes(m);
    m.def("get_self_intersections",&get_pairs,"vertices"_a,"faces"_a,
          "返回自相交面索引对，退化面为 (i,i)。");
    m.def("has_self_intersections",&has_pairs,"vertices"_a,"faces"_a,
          "检测三角面集合的自相交。");
    m.def("repair_almost_degenerate_faces",&repair_almost,
          "vertices"_a,"faces"_a,"face_indices"_a,"all_faces"_a,
          "cap_threshold"_a,"needle_threshold"_a,"collapse_length_threshold"_a,
          "flip_triangle_height_threshold"_a);
    m.def("stitch_mesh_border_pairs",&stitch_border_pairs,"vertices"_a,"faces"_a,"pairs"_a,
          "仅缝合显式选择且顶点行互不重叠的成对边界半边。");
    m.def("autorefine",&refine,"vertices"_a,"faces"_a,
          "iterations"_a=5,"grid_size"_a=23,
          "精确切分和迭代舍入；失败抛出异常。");
}
