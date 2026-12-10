// Direct-CGAL oracle for the upstream EPICK soup self-intersection and snap-rounding tests.
// This program has no dependency on the Python bindings or their mesh converters.
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/IO/polygon_soup_io.h>
#include <CGAL/Polygon_mesh_processing/autorefinement.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <string>
#include <vector>

namespace PMP = CGAL::Polygon_mesh_processing;
using K = CGAL::Exact_predicates_inexact_constructions_kernel;
using Points = std::vector<K::Point_3>;
using Faces = std::vector<std::vector<std::size_t>>;
using Pairs = std::vector<std::pair<std::size_t, std::size_t>>;

bool write_off(const char* path, const Points& points, const Faces& faces)
{
    std::ofstream out(path);
    out << std::setprecision(17) << "OFF\n" << points.size() << ' ' << faces.size() << " 0\n";
    for (const auto& p : points)
        out << p.x() << ' ' << p.y() << ' ' << p.z() << '\n';
    for (const auto& f : faces) {
        if (f.size() != 3)
            return false;
        out << "3 " << f[0] << ' ' << f[1] << ' ' << f[2] << '\n';
    }
    out.close();
    return !!out;
}

int main(int argc, char** argv)
{
    try {
        if (argc < 3 || argc > 6)
            return 2;
        Points points;
        Faces faces;
        if (!CGAL::IO::read_polygon_soup(argv[2], points, faces) ||
            !std::all_of(faces.begin(), faces.end(), [](const auto& f) { return f.size() == 3; }))
            return 3;
        const std::string op = argv[1];
        if (op == "intersections" && argc == 3) {
            Pairs pairs;
            PMP::triangle_soup_self_intersections(points, faces, std::back_inserter(pairs));
            for (auto& p : pairs)
                if (p.first > p.second)
                    std::swap(p.first, p.second);
            std::sort(pairs.begin(), pairs.end());
            pairs.erase(std::unique(pairs.begin(), pairs.end()), pairs.end());
            std::cout << "{\"has\":" << std::boolalpha << PMP::does_triangle_soup_self_intersect(points, faces)
                      << ",\"pairs\":[";
            for (std::size_t i = 0; i < pairs.size(); ++i) {
                if (i) std::cout << ',';
                std::cout << '[' << pairs[i].first << ',' << pairs[i].second << ']';
            }
            std::cout << "]}\n";
            return 0;
        }
        if (op != "snap" || (argc != 4 && argc != 6))
            return 2;
        // Use CGAL's own default arguments for the official fixture/count checks.
        // For a deliberate low-budget case use exactly the explicit settings requested.
        const auto params = CGAL::parameters::apply_iterative_snap_rounding(true);
        const bool success = argc == 4
            ? PMP::autorefine_triangle_soup(points, faces, params)
            : PMP::autorefine_triangle_soup(
                points, faces,
                params.number_of_iterations(static_cast<unsigned int>(std::stoul(argv[4])))
                      .snap_grid_size(std::stoi(argv[5])));
        if (!write_off(argv[3], points, faces))
            return 4;
        const bool intersects = !faces.empty() && PMP::does_triangle_soup_self_intersect(points, faces);
        std::cout << std::boolalpha << "{\"success\":" << success << ",\"has\":" << intersects
                  << ",\"vertices\":" << points.size() << ",\"faces\":" << faces.size() << "}\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 5;
    }
}
