#include "subdivision.h"

#include <limits>
#include <set>
#include <stdexcept>

std::tuple<compas::RowMatrixXd, compas::RowMatrixXi>
subd_catmullclark(
    Eigen::Ref<const compas::RowMatrixXd> vertices,
    const std::vector<std::vector<int>>& faces,
    unsigned int num_iterations,
    bool preserve_geometry)
{
    if (num_iterations == 0 || faces.empty() || vertices.cols() != 3 ||
        vertices.rows() > (std::numeric_limits<int>::max)() || !vertices.allFinite()) {
        throw std::invalid_argument("Expected finite Nx3 vertices, polygon faces and at least one iteration");
    }
    // 先校验索引，避免共享转换函数访问越界或静默丢面。
    for (const auto& ring : faces) {
        std::set<int> seen;
        if (ring.size() < 3) {
            throw std::invalid_argument("Each face must have at least three vertices");
        }
        for (int index : ring) {
            if (index < 0 || index >= vertices.rows() || !seen.insert(index).second) {
                throw std::invalid_argument("Invalid or repeated vertex index in polygon face");
            }
        }
    }
    compas::Mesh mesh = compas::ngon_from_vertices_and_faces(vertices, faces);
    if (mesh.number_of_faces() != faces.size()) {
        throw std::invalid_argument("Invalid polygon mesh topology: not all faces could be added");
    }
    CGAL::Subdivision_method_3::CatmullClark_subdivision(
        mesh, CGAL::parameters::number_of_iterations(num_iterations)
                  .do_not_modify_geometry(preserve_geometry));
    mesh.collect_garbage();
    for (auto face : mesh.faces()) {
        if (mesh.degree(face) != 4) {
            throw std::runtime_error("Catmull-Clark produced a non-quad face");
        }
    }
    return compas::quadmesh_to_vertices_and_faces(mesh);
}

std::tuple<compas::RowMatrixXd, compas::RowMatrixXi>
subd_loop(
    Eigen::Ref<const compas::RowMatrixXd> vertices,
    Eigen::Ref<const compas::RowMatrixXi> faces,
    unsigned int num_iterations,
    bool preserve_geometry)
{
    if (preserve_geometry) {
        if (vertices.cols() != 3 || !vertices.allFinite() ||
            vertices.rows() > (std::numeric_limits<int>::max)() ||
            faces.cols() != 3 || faces.rows() == 0) {
            throw std::invalid_argument("Expected finite Nx3 vertices and nonempty Mx3 triangular faces");
        }
        std::vector<bool> used(static_cast<std::size_t>(vertices.rows()), false);
        for (Eigen::Index i = 0; i < faces.rows(); ++i) {
            const int a = faces(i, 0), b = faces(i, 1), c = faces(i, 2);
            if (a < 0 || b < 0 || c < 0 || a >= vertices.rows() ||
                b >= vertices.rows() || c >= vertices.rows() || a == b || a == c || b == c) {
                throw std::invalid_argument("Invalid or repeated vertex index in triangle");
            }
            used[a] = used[b] = used[c] = true;
        }
        for (bool referenced : used) {
            if (!referenced) throw std::invalid_argument("Loop linear subdivision does not accept isolated vertices");
        }
    }
    compas::Mesh mesh = compas::mesh_from_vertices_and_faces(vertices, faces);
    if (preserve_geometry && (mesh.number_of_faces() != static_cast<std::size_t>(faces.rows()) ||
                              !CGAL::is_valid_polygon_mesh(mesh))) {
        throw std::invalid_argument("Invalid triangular mesh topology");
    }
    CGAL::Subdivision_method_3::Loop_subdivision(
        mesh, CGAL::parameters::number_of_iterations(num_iterations)
                  .do_not_modify_geometry(preserve_geometry));
    mesh.collect_garbage();
    return compas::mesh_to_vertices_and_faces(mesh);
}

std::tuple<compas::RowMatrixXd, compas::RowMatrixXi>
subd_sqrt3(
    Eigen::Ref<const compas::RowMatrixXd> vertices,
    Eigen::Ref<const compas::RowMatrixXi> faces,
    unsigned int num_iterations)
{
    compas::Mesh mesh = compas::mesh_from_vertices_and_faces(vertices, faces);
    CGAL::Subdivision_method_3::Sqrt3_subdivision(mesh, CGAL::parameters::number_of_iterations(num_iterations));
    mesh.collect_garbage();
    return compas::mesh_to_vertices_and_faces(mesh);
}

void bind_doo_sabin(nb::module_& m);

NB_MODULE(_subdivision, m) {
    bind_doo_sabin(m);

    m.def(
        "subd_catmullclark",
        &subd_catmullclark,
        "Catmull-Clark subdivision of a polygonal mesh.\n\n"
        "Parameters\n"
        "----------\n"
        "vertices : array-like\n"
        "    Matrix of vertex positions (Nx3, float64)\n"
        "faces : list\n"
        "    List of face vertex indices (list of lists)\n"
        "num_iterations : int\n"
        "    Number of subdivision steps\n"
        "preserve_geometry : bool\n"
        "    Use the native linear mask instead of smoothing.\n"
        "\n"
        "Returns\n"
        "-------\n"
        "tuple\n"
        "    - Matrix of subdivided vertex positions (Mx3, float64)\n"
        "    - Matrix of subdivided face vertex indices (Px4, int32)",
        "vertices"_a,
        "faces"_a,
        "num_iterations"_a,
        "preserve_geometry"_a = false);

    m.def(
        "subd_loop",
        &subd_loop,
        "Loop subdivision of a triangular mesh.\n\n"
        "Parameters\n"
        "----------\n"
        "vertices : array-like\n"
        "    Matrix of vertex positions (Nx3, float64)\n"
        "faces : array-like\n"
        "    Matrix of face vertex indices (Mx3, int32)\n"
        "num_iterations : int\n"
        "    Number of subdivision steps\n"
        "\n"
        "Returns\n"
        "-------\n"
        "tuple\n"
        "    - Matrix of subdivided vertex positions (Px3, float64)\n"
        "    - Matrix of subdivided face vertex indices (Qx3, int32)",
        "vertices"_a,
        "faces"_a,
        "num_iterations"_a,
        "preserve_geometry"_a = false);

    m.def(
        "subd_sqrt3",
        &subd_sqrt3,
        "Sqrt3 subdivision of a triangular mesh.\n\n"
        "Parameters\n"
        "----------\n"
        "vertices : array-like\n"
        "    Matrix of vertex positions (Nx3, float64)\n"
        "faces : array-like\n"
        "    Matrix of face vertex indices (Mx3, int32)\n"
        "num_iterations : int\n"
        "    Number of subdivision steps\n"
        "\n"
        "Returns\n"
        "-------\n"
        "tuple\n"
        "    - Matrix of subdivided vertex positions (Px3, float64)\n"
        "    - Matrix of subdivided face vertex indices (Qx3, int32)",
        "vertices"_a,
        "faces"_a,
        "num_iterations"_a);
}
