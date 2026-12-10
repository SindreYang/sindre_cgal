// Direct CGAL oracle for the official tetrahedral-remeshing sphere.mesh regression.
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/SMDS_3/tet_soup_to_c3t3.h>
#include <CGAL/Tetrahedral_remeshing/Remeshing_triangulation_3.h>
#include <CGAL/tetrahedral_remeshing.h>

#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

using Kernel = CGAL::Exact_predicates_inexact_constructions_kernel;
using Triangulation = CGAL::Tetrahedral_remeshing::Remeshing_triangulation_3<Kernel>;

int main(int argc, char** argv) {
  if (argc != 3) {
    std::cerr << "Usage: volume_oracle sphere.mesh output.txt\n";
    return EXIT_FAILURE;
  }
  std::ifstream input(argv[1]);
  Triangulation mesh;
  if (!input || !CGAL::SMDS_3::build_triangulation_from_file(input, mesh))
    throw std::runtime_error("Failed to read the pinned Medit input with CGAL.");
  // Match the Python interface's boundary policy; upstream's demonstration uses
  // the same target length but allows boundary remeshing.
  CGAL::tetrahedral_isotropic_remeshing(
      mesh, 0.1, CGAL::parameters::number_of_iterations(1).remesh_boundaries(false));

  std::ofstream output(argv[2]);
  output.exceptions(std::ios::failbit | std::ios::badbit);
  output << std::setprecision(17);
  for (auto it = mesh.finite_cells_begin(); it != mesh.finite_cells_end(); ++it) {
    output << it->subdomain_index();
    for (int i=0; i<4; ++i) {
      const auto& p = it->vertex(i)->point();
      output << ' ' << p.x() << ' ' << p.y() << ' ' << p.z();
    }
    output << '\n';
  }
}
