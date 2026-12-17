// 三角网格参数化共享的圆盘拓扑、原始行号和 UV 校验。
#pragma once

#include "checked_mesh_query.h"
#include "surface_uv_arap.h"
#include <CGAL/Polygon_2_algorithms.h>
#include <CGAL/Polygon_mesh_processing/connected_components.h>
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/boost/graph/border.h>
#include <array>
#include <iterator>
#include <limits>
#include <vector>

namespace surface_uv {
using mesh_query::Mesh;
using mesh_query::VRef;
using mesh_query::FRef;
using Point2 = compas::Kernel::Point_2;
using Halfedge = Mesh::Halfedge_index;
using Vertex = Mesh::Vertex_index;
using MatD = compas::RowMatrixXd;
namespace PMP = CGAL::Polygon_mesh_processing;
namespace SMP = CGAL::Surface_mesh_parameterization;

struct Disk {
    Mesh mesh;
    Halfedge border;
};

inline Mesh checked_triangle_surface(VRef vertices, FRef faces)
{
    if (faces.rows() > (std::numeric_limits<int>::max)() / 3)
        throw std::invalid_argument("Mesh exceeds 32-bit triangle capacity");
    auto mesh = mesh_query::make_query_mesh(vertices, faces);
    if (mesh.number_of_faces() == 0 || !CGAL::is_valid_polygon_mesh(mesh))
        throw std::invalid_argument("Expected a nonempty valid triangulated disk or surface");
    for (auto v : mesh.vertices())
        if (mesh.is_isolated(v)) throw std::invalid_argument("A UV mesh cannot have isolated vertices");
    std::vector<Halfedge> fans;
    PMP::non_manifold_vertices(mesh, std::back_inserter(fans));
    if (!fans.empty()) throw std::invalid_argument("A UV mesh cannot have nonmanifold vertices");
    return mesh;
}

inline Disk checked_disk(VRef vertices, FRef faces)
{
    auto mesh = checked_triangle_surface(vertices, faces);
    auto components = mesh.add_property_map<Mesh::Face_index, std::size_t>("f:uv_component", 0).first;
    std::vector<Halfedge> borders;
    CGAL::extract_boundary_cycles(mesh, std::back_inserter(borders));
    const auto chi = static_cast<Eigen::Index>(mesh.number_of_vertices())
        - static_cast<Eigen::Index>(mesh.number_of_edges()) + static_cast<Eigen::Index>(mesh.number_of_faces());
    if (PMP::connected_components(mesh, components) != 1 || borders.size() != 1 || chi != 1)
        throw std::invalid_argument("Expected one connected disk with a single boundary; cut the mesh first");
    return {std::move(mesh), borders[0]};
}

// 选中边界顶点对时允许 genus-0 带孔曲面，只将该环作为外边界。
inline Disk checked_holed_chart(VRef vertices, FRef faces, const std::array<int,2>& edge)
{
    auto mesh=checked_triangle_surface(vertices,faces);
    auto components=mesh.add_property_map<Mesh::Face_index,std::size_t>("f:uv_component",0).first;
    std::vector<Halfedge> borders;
    CGAL::extract_boundary_cycles(mesh,std::back_inserter(borders));
    const auto chi=static_cast<std::ptrdiff_t>(mesh.number_of_vertices())
        -static_cast<std::ptrdiff_t>(mesh.number_of_edges())
        +static_cast<std::ptrdiff_t>(mesh.number_of_faces());
    if (PMP::connected_components(mesh,components)!=1 || borders.size()<2
        || chi!=2-static_cast<std::ptrdiff_t>(borders.size()))
        throw std::invalid_argument("Expected one genus-zero triangle surface with one or more holes");
    if (edge[0]<0 || edge[1]<0 || edge[0]>=vertices.rows() || edge[1]>=vertices.rows() || edge[0]==edge[1])
        throw std::invalid_argument("Invalid outer boundary edge vertex indices");
    auto h=mesh.halfedge(Vertex(edge[0]),Vertex(edge[1]));
    if (h==Mesh::null_halfedge())
        throw std::invalid_argument("Outer boundary edge must be an existing boundary edge");
    if (!mesh.is_border(h))
        h=mesh.opposite(h);
    if (!mesh.is_border(h))
        throw std::invalid_argument("Outer boundary edge must be an existing boundary edge");
    return {std::move(mesh),h};
}

// 允许全局镜像；零三角形或局部方向混杂统一返回 COLLINEAR。
inline CGAL::Orientation exact_uv_orientation(FRef faces, VRef uv)
{
    auto sign = CGAL::COLLINEAR;
    for (Eigen::Index i = 0; i < faces.rows(); ++i) {
        const auto p = [&](int j) { return Point2(uv(faces(i, j), 0), uv(faces(i, j), 1)); };
        const auto orientation = CGAL::orientation(p(0), p(1), p(2));
        if (orientation == CGAL::COLLINEAR || (sign != CGAL::COLLINEAR && orientation != sign))
            return CGAL::COLLINEAR;
        sign = orientation;
    }
    return sign;
}

inline bool simple_outline(const Mesh& mesh, Halfedge border, VRef uv)
{
    std::vector<Point2> outline;
    for (auto h : CGAL::halfedges_around_face(border, mesh)) {
        const auto v = mesh.source(h).idx();
        outline.emplace_back(uv(v, 0), uv(v, 1));
    }
    return CGAL::is_simple_2(outline.begin(), outline.end(), compas::Kernel{});
}

inline UVMap empty_uv_map(Mesh& mesh)
{
    const auto nan = std::numeric_limits<double>::quiet_NaN();
    return mesh.add_property_map<Vertex, Point2>("v:query_uv", Point2(nan, nan)).first;
}

inline MatD read_uv(const Mesh& mesh, const UVMap& uv)
{
    MatD result(mesh.number_of_vertices(), 2);
    for (auto v : mesh.vertices()) result.row(v.idx()) << uv[v].x(), uv[v].y();
    if (!result.allFinite()) throw std::runtime_error("Missing or non-finite UV coordinates");
    return result;
}
} // namespace surface_uv
