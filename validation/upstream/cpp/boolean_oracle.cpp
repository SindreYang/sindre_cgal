// Independent native reference for sindre_cgal's binary mesh booleans.
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Polygon_mesh_processing/corefinement.h>
#include <CGAL/Polygon_mesh_processing/measure.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/boost/graph/IO/polygon_mesh_io.h>
#include <CGAL/boost/graph/helpers.h>
#include <CGAL/version.h>

#include <array>
#include <optional>
#include <iomanip>
#include <iostream>
#include <string_view>

using Kernel = CGAL::Exact_predicates_inexact_constructions_kernel;
using Mesh = CGAL::Surface_mesh<Kernel::Point_3>;
namespace PMP = CGAL::Polygon_mesh_processing;

int main(int argc, char** argv)
{
    if (argc != 4)
        return 2;
    static_assert(CGAL_VERSION_NR == 1060211000); // audited upstream release
    Mesh a, b, out;
    if (!CGAL::IO::read_polygon_mesh(argv[2], a) || !CGAL::IO::read_polygon_mesh(argv[3], b))
        return 3;
    if (!CGAL::is_triangle_mesh(a) || !CGAL::is_triangle_mesh(b)
        || !CGAL::is_closed(a) || !CGAL::is_closed(b))
        return 4;

    auto constrained = out.add_property_map<Mesh::Edge_index, bool>("e:intersection", false).first;
    auto np = CGAL::parameters::default_values();
    auto npout = CGAL::parameters::edge_is_constrained_map(constrained);
    bool ok;
    const std::string_view op(argv[1]);
    if (op == "multi_fixture") {
        std::array<Mesh, 4> results;
        std::array<std::optional<Mesh*>, 4> requests{&results[0], &results[1], std::nullopt, &results[3]};
        const auto flags = PMP::corefine_and_compute_boolean_operations(a, b, requests);
        for (std::size_t j = 0; j < requests.size(); ++j) {
            std::cout << requests[j].has_value() << ' ' << flags[j] << ' ';
            auto& result = results[j];
            if (requests[j] && flags[j] && !result.is_empty() &&
                (!CGAL::is_closed(result) || !CGAL::is_triangle_mesh(result)))
                return 6;
            std::cout << result.number_of_faces() << ' '
                      << (result.is_empty() ? 0.0 : PMP::volume(result)) << ' '
                      << (result.is_empty() ? 0.0 : PMP::area(result)) << '\n';
        }
        return 0;
    }
    if (op == "union")
        ok = PMP::corefine_and_compute_union(a, b, out, np, np, npout);
    else if (op == "intersection")
        ok = PMP::corefine_and_compute_intersection(a, b, out, np, np, npout);
    else if (op == "difference")
        ok = PMP::corefine_and_compute_difference(a, b, out, np, np, npout);
    else
        return 5;

    if (!ok) {
        std::cout << "0\n";
        return 0;
    }
    const bool closed = CGAL::is_closed(out);
    if (!closed || !CGAL::is_triangle_mesh(out))
        return 6;
    std::cout << std::setprecision(17)
              << "1 " << out.number_of_faces() << ' '
              << (out.is_empty() ? 0.0 : PMP::volume(out)) << ' '
              << (out.is_empty() ? 0.0 : PMP::area(out)) << '\n';
    for (auto edge : out.edges()) {
        if (!constrained[edge])
            continue;
        const auto halfedge = out.halfedge(edge);
        for (const auto& point : {out.point(out.source(halfedge)), out.point(out.target(halfedge))})
            std::cout << point.x() << ' ' << point.y() << ' ' << point.z() << ' ';
        std::cout << '\n';
    }
    return 0;
}
