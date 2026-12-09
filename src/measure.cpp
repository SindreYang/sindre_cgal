#include "measure.h"
#include <CGAL/Polygon_mesh_processing/compute_normal.h>
#include <CGAL/Polygon_mesh_processing/connected_components.h>
#include <CGAL/Polygon_mesh_processing/detect_features.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

double
pmp_area(
    Eigen::Ref<const compas::RowMatrixXd> vertices,
    Eigen::Ref<const compas::RowMatrixXi> faces)
{
    compas::Mesh mesh = compas::mesh_from_vertices_and_faces(vertices, faces);
    double area = CGAL::Polygon_mesh_processing::area(mesh);
    return area;
}

double
pmp_volume(
    Eigen::Ref<const compas::RowMatrixXd> vertices,
    Eigen::Ref<const compas::RowMatrixXi> faces)
{
    compas::Mesh mesh = compas::mesh_from_vertices_and_faces(vertices, faces);
    double volume = CGAL::Polygon_mesh_processing::volume(mesh);
    int a = 0;
    return volume;
}

std::vector<double>
pmp_centroid(
    Eigen::Ref<const compas::RowMatrixXd> vertices,
    Eigen::Ref<const compas::RowMatrixXi> faces)
{
    compas::Mesh mesh = compas::mesh_from_vertices_and_faces(vertices, faces);
    compas::Kernel::Point_3 centroid = CGAL::Polygon_mesh_processing::centroid(mesh);
    return std::vector<double>{centroid.x(), centroid.y(), centroid.z()};
}


namespace {
namespace PMP = CGAL::Polygon_mesh_processing;
using VRef = Eigen::Ref<const compas::RowMatrixXd>;
using FRef = Eigen::Ref<const compas::RowMatrixXi>;
using Mesh = compas::Mesh;

// 校验拓扑和索引，禁止原生转换静默丢面。
Mesh make_query_mesh(VRef v, FRef f)
{
    const auto limit = (std::numeric_limits<int>::max)();
    if (v.cols() != 3 || f.cols() != 3 || !v.allFinite() || v.rows() > limit || f.rows() > limit) {
        throw std::invalid_argument("Expected finite vertices and 32-bit triangle indices");
    }
    const auto point = [&](int i) { return compas::Point(v(i,0), v(i,1), v(i,2)); };
    for (Eigen::Index i = 0; i < f.rows(); ++i) {
        if ((f.row(i).array() < 0).any() || (f.row(i).array() >= v.rows()).any()) {
            throw std::invalid_argument("Face index out of range");
        }
        if (CGAL::collinear(point(f(i,0)), point(f(i,1)), point(f(i,2)))) {
            throw std::invalid_argument("Degenerate triangle");
        }
    }
    auto mesh = compas::mesh_from_vertices_and_faces(v, f);
    if (mesh.number_of_faces() != static_cast<std::size_t>(f.rows())) {
        throw std::invalid_argument("Invalid mesh topology: triangle insertion rejected");
    }
    return mesh;
}

compas::RowMatrixXd face_areas(VRef v, FRef f)
{
    const auto mesh = make_query_mesh(v, f);
    compas::RowMatrixXd result(f.rows(), 1);
    for (auto face : mesh.faces()) result(face.idx(), 0) = CGAL::to_double(PMP::face_area(face, mesh));
    if (!result.allFinite()) throw std::overflow_error("Face area is not finite");
    return result;
}

std::tuple<compas::RowMatrixXd, compas::RowMatrixXd> mesh_normals(VRef v, FRef f)
{
    auto mesh = make_query_mesh(v, f);
    const auto zero = compas::Vector(CGAL::NULL_VECTOR);
    auto face_map = mesh.add_property_map<Mesh::Face_index, compas::Vector>("f:query_normal", zero).first;
    auto vertex_map = mesh.add_property_map<Mesh::Vertex_index, compas::Vector>("v:query_normal", zero).first;
    PMP::compute_normals(mesh, vertex_map, face_map);
    compas::RowMatrixXd faces(f.rows(), 3), vertices(v.rows(), 3);
    for (auto i : mesh.faces()) {
        const auto n = face_map[i];
        faces.row(i.idx()) << n.x(), n.y(), n.z();
    }
    for (auto i : mesh.vertices()) {
        const auto n = vertex_map[i];
        vertices.row(i.idx()) << n.x(), n.y(), n.z();
    }
    if (!faces.allFinite() || !vertices.allFinite()) throw std::overflow_error("Normal is not finite");
    return {std::move(faces), std::move(vertices)};
}

compas::RowMatrixXi sharp_edges(VRef v, FRef f, double angle, bool include_boundary)
{
    if (!std::isfinite(angle) || angle < 0.0 || angle > 180.0) {
        throw std::invalid_argument("angle must be between 0 and 180 degrees");
    }
    auto mesh = make_query_mesh(v, f);
    auto feature = mesh.add_property_map<Mesh::Edge_index, bool>("e:query_sharp", false).first;
    PMP::detect_sharp_edges(mesh, angle, feature);
    std::vector<std::pair<int, int>> pairs;
    for (auto e : mesh.edges()) {
        if (mesh.is_border(e) ? include_boundary : feature[e]) {
            const auto h = mesh.halfedge(e);
            const int a = static_cast<int>(mesh.source(h).idx());
            const int b = static_cast<int>(mesh.target(h).idx());
            pairs.emplace_back(std::min(a, b), std::max(a, b));
        }
    }
    std::sort(pairs.begin(), pairs.end());
    compas::RowMatrixXi result(pairs.size(), 2);
    for (std::size_t i = 0; i < pairs.size(); ++i) result.row(i) << pairs[i].first, pairs[i].second;
    return result;
}

compas::RowMatrixXi component_ids(VRef v, FRef f)
{
    auto mesh = make_query_mesh(v, f);
    auto map = mesh.add_property_map<Mesh::Face_index, std::size_t>("f:query_component", 0).first;
    PMP::connected_components(mesh, map);
    compas::RowMatrixXi result(f.rows(), 1);
    for (auto face : mesh.faces()) result(face.idx(), 0) = static_cast<int>(map[face]);
    return result;
}
} // namespace

NB_MODULE(_measure, m) {
    m.def("face_areas", &face_areas, "vertices"_a, "faces"_a);
    m.def("normals", &mesh_normals, "vertices"_a, "faces"_a);
    m.def("sharp_edges", &sharp_edges, "vertices"_a, "faces"_a, "angle"_a, "include_boundary"_a);
    m.def("component_ids", &component_ids, "vertices"_a, "faces"_a);


    m.def(
        "area",
        &pmp_area,
        "Calculate the surface area of a mesh",
        "vertices"_a,
        "faces"_a);

    m.def(
        "volume",
        &pmp_volume,
        "Calculate the volume enclosed by a mesh",
        "vertices"_a,
        "faces"_a);

    m.def(
        "centroid",
        &pmp_centroid,
        "Calculate the centroid of a mesh",
        "vertices"_a,
        "faces"_a);
}