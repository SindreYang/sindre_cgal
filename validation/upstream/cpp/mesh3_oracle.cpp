// Direct CGAL Mesh_3 reference for the official test/Mesh_3/data/sphere.off.
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Mesh_complex_3_in_triangulation_3.h>
#include <CGAL/Mesh_criteria_3.h>
#include <CGAL/Mesh_triangulation_3.h>
#include <CGAL/Polyhedral_mesh_domain_with_features_3.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/make_mesh_3.h>

#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

using Kernel = CGAL::Exact_predicates_inexact_constructions_kernel;
using Surface = CGAL::Surface_mesh<Kernel::Point_3>;
using Domain = CGAL::Polyhedral_mesh_domain_with_features_3<Kernel, Surface>;
using Triangulation = CGAL::Mesh_triangulation_3<Domain, CGAL::Default, CGAL::Sequential_tag>::type;
using Complex = CGAL::Mesh_complex_3_in_triangulation_3<Triangulation, Domain::Corner_index, Domain::Curve_index>;

int main(int argc, char** argv) {
  if (argc != 3) {
    std::cerr << "Usage: mesh3_oracle sphere.off output.txt\n";
    return EXIT_FAILURE;
  }
  std::ifstream input(argv[1]);
  Surface surface;
  if (!(input >> surface) || surface.is_empty() || !CGAL::is_closed(surface) || !CGAL::is_triangle_mesh(surface))
    throw std::runtime_error("Expected the official closed triangular OFF input.");

  CGAL::Random rng(0);
  Domain domain(surface, &rng);
  domain.detect_features(60.0);
  namespace params = CGAL::parameters;
  const CGAL::Mesh_criteria_3<Triangulation> criteria(
     params::edge_size(0.18).facet_angle(25.0).facet_size(0.18)
       .facet_distance(0.18 / 10).cell_radius_edge_ratio(3.0).cell_size(0.18));
  auto mesh = CGAL::make_mesh_3<Complex>(domain, criteria, params::no_perturb().no_exude().manifold());
  if (mesh.number_of_cells_in_complex() == 0)
    throw std::runtime_error("CGAL Mesh_3 produced no cells.");
  std::ofstream output(argv[2]);
  output.exceptions(std::ios::failbit | std::ios::badbit);
  output << std::setprecision(17);
  for (auto it = mesh.cells_in_complex_begin(); it != mesh.cells_in_complex_end(); ++it) {
    output << mesh.subdomain_index(it);
    for (int i = 0; i < 4; ++i) {
      const auto& p = it->vertex(i)->point().point();
      output << ' ' << p.x() << ' ' << p.y() << ' ' << p.z();
    }
    output << '\n';
  }
}
