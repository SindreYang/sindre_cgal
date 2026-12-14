// 独立调用固定版本 CGAL；不链接或包含 sindre_cgal 绑定。
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/mesh_segmentation.h>

#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

using Kernel = CGAL::Exact_predicates_inexact_constructions_kernel;
using Mesh = CGAL::Surface_mesh<Kernel::Point_3>;

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "Usage: segmentation_oracle input.txt output.txt\n";
        return EXIT_FAILURE;
    }
    std::ifstream input(argv[1]);
    input.exceptions(std::ios::failbit | std::ios::badbit);
    std::size_t vertex_count, face_count, rays, clusters;
    double cone_degrees, smoothing;
    input >> vertex_count >> face_count >> rays >> cone_degrees >> clusters >> smoothing;
    Mesh mesh;
    std::vector<Mesh::Vertex_index> vertices;
    for (std::size_t i = 0; i < vertex_count; ++i) {
        double x, y, z;
        input >> x >> y >> z;
        vertices.push_back(mesh.add_vertex(Kernel::Point_3(x, y, z)));
    }
    std::vector<Mesh::Face_index> face_order;
    for (std::size_t i = 0; i < face_count; ++i) {
        std::size_t a, b, c;
        input >> a >> b >> c;
        const auto face = mesh.add_face(vertices.at(a), vertices.at(b), vertices.at(c));
        if (face == Mesh::null_face())
            throw std::runtime_error("Invalid triangle topology in parity fixture");
        face_order.push_back(face);
    }
    std::ofstream output(argv[2]);
    output.exceptions(std::ios::failbit | std::ios::badbit);
    output << std::setprecision(std::numeric_limits<double>::max_digits10);
    auto sdf = mesh.add_property_map<Mesh::Face_index, double>("f:sdf", -1.).first;
    if (clusters == 0) {
        CGAL::sdf_values(mesh, sdf, cone_degrees * std::numbers::pi_v<double> / 180., rays, false);
        for (const auto face : face_order) output << sdf[face] << ' ';
        output << '\n';
        CGAL::sdf_values_postprocessing(mesh, sdf);
        for (const auto face : face_order) output << sdf[face] << ' ';
        output << '\n';
    } else {
        for (const auto face : face_order) input >> sdf[face];
        auto labels = mesh.add_property_map<Mesh::Face_index, std::size_t>("f:labels", 0).first;
        for (const bool raw_clusters : {false, true}) {
            output << CGAL::segmentation_from_sdf_values(mesh, sdf, labels, clusters, smoothing, raw_clusters);
            for (const auto face : face_order) output << ' ' << labels[face];
            output << '\n';
        }
    }
}
