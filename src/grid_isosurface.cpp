// 规则格点标量场等值面，输出数组而不是文件。
#include "compas.h"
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
    int method, bool quads)
{
    const auto nx = scalar.rows();
    if (nx < 2 || ny < 2 || nz < 2 || nx > std::numeric_limits<int>::max()
        || scalar.cols() != static_cast<Eigen::Index>(ny) * nz || !scalar.allFinite()
        || !origin.allFinite() || !spacing.allFinite() || (spacing.array() <= 0.).any()
        || !std::isfinite(level) || method < 0 || method > 2 || (quads && method != 2))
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
            CGAL::parameters::do_not_triangulate_faces(true).constrain_to_cell(true));
    } else {
        IS::Marching_cubes_domain_3 domain{grid, values};
        IS::marching_cubes<CGAL::Sequential_tag>(domain, level, vertices, faces,
            CGAL::parameters::use_topologically_correct_marching_cubes(method == 1));
    }
    if (vertices.size() > std::numeric_limits<int>::max())
        throw std::overflow_error("Too many isosurface vertices for int32 indices");
    compas::RowMatrixXd V(vertices.size(),3);
    const auto output_count = faces.size() * (method == 2 && !quads ? 2 : 1);
    compas::RowMatrixXi F(output_count,width);
    for (std::size_t i=0; i<vertices.size(); ++i)
        V.row(i) << vertices[i].x(), vertices[i].y(), vertices[i].z();
    if (!V.allFinite())
        throw std::runtime_error("CGAL produced nonfinite isosurface coordinates");
    using Predicate = CGAL::Exact_predicates_inexact_constructions_kernel;
    const Predicate::Collinear_3 collinear{};
    auto point = [&](std::size_t i) { return Predicate::Point_3(V(i,0),V(i,1),V(i,2)); };
    for (std::size_t i=0; i<faces.size(); ++i) {
        const int native_width = method == 2 ? 4 : 3;
        if (faces[i].size() != static_cast<std::size_t>(native_width))
            throw std::runtime_error("CGAL produced an unexpected polygon size");
        std::array<int,4> ids{};
        for (int j=0; j<native_width; ++j) {
            if (faces[i][j] >= vertices.size())
                throw std::runtime_error("CGAL produced an invalid isosurface index");
            ids[j] = static_cast<int>(faces[i][j]);
        }
        auto nondegenerate = [&](int a,int b,int c) {
            return !collinear(point(ids[a]),point(ids[b]),point(ids[c]));
        };
        if (method == 2 && !quads) {
            // CGAL 的 DC 内置三角化可在平面上生成退化的中心扇形。
            // 保留原四边形顶点和绕序，选择可用的对角线，不引入新顶点。
            const bool ac = nondegenerate(0,1,2) && nondegenerate(0,2,3);
            const bool bd = nondegenerate(0,1,3) && nondegenerate(1,2,3);
            if (!ac && !bd)
                throw std::runtime_error("Degenerate polygon; try a different method or isovalue");
            const double ac_length = (V.row(ids[0])-V.row(ids[2])).stableNorm();
            const double bd_length = (V.row(ids[1])-V.row(ids[3])).stableNorm();
            if (ac && (!bd || ac_length <= bd_length)) {
                F.row(2*i) << ids[0],ids[1],ids[2];
                F.row(2*i+1) << ids[0],ids[2],ids[3];
            } else {
                F.row(2*i) << ids[0],ids[1],ids[3];
                F.row(2*i+1) << ids[1],ids[2],ids[3];
            }
        } else {
            for (int j=0; j<width; ++j) {
                if (!nondegenerate(j,(j+1)%width,(j+2)%width))
                    throw std::runtime_error("Degenerate polygon; try a different method or isovalue");
                F(i,j) = ids[j];
            }
        }
    }
    return {std::move(V),std::move(F)};
}
}

NB_MODULE(_grid_isosurface, m) { m.def("extract", &extract); }
