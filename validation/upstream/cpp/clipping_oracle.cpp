// Direct CGAL reproduction of the plane cases in v6.2.1 test_pmp_clip.cpp.
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Polygon_mesh_processing/clip.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/boost/graph/helpers.h>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

int main(int argc, char** argv)
{
    if (argc != 7) {
        std::cerr << "usage: clipping_oracle input.off a b c d cap(0|1)\n";
        return 2;
    }
    try {
        using Kernel = CGAL::Exact_predicates_inexact_constructions_kernel;
        CGAL::Surface_mesh<Kernel::Point_3> mesh;
        std::ifstream source(argv[1]);
        if (!(source >> mesh) || !CGAL::is_triangle_mesh(mesh))
            throw std::runtime_error("expected a triangle OFF mesh");
        const Kernel::Plane_3 plane(std::stod(argv[2]), std::stod(argv[3]),
                                    std::stod(argv[4]), std::stod(argv[5]));
        const std::string cap(argv[6]);
        if (plane.is_degenerate() || (cap != "0" && cap != "1"))
            throw std::runtime_error("expected a non-degenerate plane and binary cap flag");
        // Use the official test kernel and the default compact-side behavior.
        if (!CGAL::Polygon_mesh_processing::clip(mesh, plane,
                CGAL::parameters::clip_volume(cap == "1")))
            throw std::runtime_error("direct CGAL did not produce a manifold result");
        mesh.collect_garbage();
        std::cout << std::setprecision(17) << mesh;
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
