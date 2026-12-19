// 规则格点标量场等值面，输出数组而不是文件。
#include "compas.h"
#include "isosurface_output.h"
#include <nanobind/stl/pair.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/Isosurfacing_3/Cartesian_grid_3.h>
#include <CGAL/Isosurfacing_3/Interpolated_discrete_gradients_3.h>
#include <CGAL/Isosurfacing_3/Interpolated_discrete_values_3.h>
#include <CGAL/Isosurfacing_3/Dual_contouring_domain_3.h>
#include <CGAL/Isosurfacing_3/Marching_cubes_domain_3.h>
#include <CGAL/Isosurfacing_3/dual_contouring_3.h>
#include <CGAL/Isosurfacing_3/marching_cubes_3.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {
namespace IS = CGAL::Isosurfacing;
using K = CGAL::Simple_cartesian<double>;
using Grid = IS::Cartesian_grid_3<K>;
using Values = IS::Interpolated_discrete_values_3<Grid>;

std::pair<compas::RowMatrixXd, compas::RowMatrixXi> extract(
    Eigen::Ref<const compas::RowMatrixXd> scalar, int ny, int nz,
    const Eigen::Vector3d& origin, const Eigen::Vector3d& spacing, double level,
    int method, bool quads, bool native_triangulation, bool constrain)
{
    const auto nx = scalar.rows();
    if (nx < 2 || ny < 2 || nz < 2 || nx > std::numeric_limits<int>::max()
        || scalar.cols() != static_cast<Eigen::Index>(ny) * nz || !scalar.allFinite()
        || !origin.allFinite() || !spacing.allFinite() || (spacing.array() <= 0.).any()
        || !std::isfinite(level) || method < 0 || method > 2 || (quads && method != 2)
        || (native_triangulation && (method!=2 || quads)) || (!constrain && method!=2))
        throw std::invalid_argument("Invalid grid shape, coordinates, values or method");
    Eigen::Vector3d span = spacing.cwiseProduct(Eigen::Vector3d(nx-1, ny-1, nz-1));
    Eigen::Vector3d end = origin + span;
    if (!span.allFinite() || !(end-origin).allFinite() || !end.allFinite() || ((origin + spacing).array() <= origin.array()).any()
        || ((end - spacing).array() >= end.array()).any())
        throw std::invalid_argument("Grid coordinates cannot be represented distinctly");
    const int width = quads ? 4 : 3;
    if (level < scalar.minCoeff() || level > scalar.maxCoeff() || scalar.minCoeff() == scalar.maxCoeff())
        return {compas::RowMatrixXd(0, 3), compas::RowMatrixXi(0, width)};

    if (!std::isfinite(scalar.maxCoeff() - scalar.minCoeff()))
        throw std::invalid_argument("Scalar range is too large; rescale values and level");

    Grid grid(CGAL::Bbox_3(origin.x(), origin.y(), origin.z(), end.x(), end.y(), end.z()),
              std::array<std::size_t, 3>{std::size_t(nx), std::size_t(ny), std::size_t(nz)});
    Values values{grid};
    for (Eigen::Index x=0; x<nx; ++x)
        for (int y=0; y<ny; ++y)
            for (int z=0; z<nz; ++z)
                values(x,y,z) = scalar(x,static_cast<Eigen::Index>(y)*nz+z);
    std::vector<K::Point_3> vertices;
    std::vector<std::vector<std::size_t>> faces;
    if (method == 2) {
        IS::Interpolated_discrete_gradients_3<Grid> gradients{grid};
        gradients.compute_discrete_gradients(values);
        IS::Dual_contouring_domain_3 domain{grid, values, gradients};
        IS::dual_contouring<CGAL::Sequential_tag>(domain, level, vertices, faces,
            CGAL::parameters::do_not_triangulate_faces(!native_triangulation).constrain_to_cell(constrain));
    } else {
        IS::Marching_cubes_domain_3 domain{grid, values};
        IS::marching_cubes<CGAL::Sequential_tag>(domain, level, vertices, faces,
            CGAL::parameters::use_topologically_correct_marching_cubes(method == 1));
    }
    return isosurface_output::format(vertices,faces,method,quads,native_triangulation);
}
}

NB_MODULE(_grid_isosurface,m)
{
    m.def("extract",&extract,"scalar"_a,"ny"_a,"nz"_a,"origin"_a,"spacing"_a,"level"_a,
        "method"_a,"quads"_a,"native_triangulation"_a=false,"constrain_to_cell"_a=true);
}
