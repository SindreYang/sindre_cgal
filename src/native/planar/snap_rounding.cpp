// 通过 CGAL 原生 SR / ISR 构造像素中心折线，保留输入线段对应关系。
#include "planar_segments.h"
#include <CGAL/Snap_rounding_2.h>
#include <CGAL/Snap_rounding_traits_2.h>
#include <nanobind/stl/vector.h>
#include <list>

namespace {
using namespace planar;
using Traits = CGAL::Snap_rounding_traits_2<Kernel>;

std::vector<Matrix> snap(const Matrix& rows, double pixel_size, bool iterated, bool integer_grid)
{
    if (!(pixel_size > 0) || !std::isfinite(pixel_size))
        throw std::invalid_argument("Expected positive finite pixel size");
    const auto input = read_segments(rows);
    if (input.empty()) return {};
    // CGAL 先用 double 估算像素格号；限制其范围，避免浮点退化或长时间修正取整。
    const double grid_max = rows.cwiseAbs().maxCoeff() / pixel_size;
    if (!(grid_max <= 1e14) || pixel_size < 1e-140 || pixel_size > 1e140)
        throw std::invalid_argument("Rescale coordinates or adjust pixel size");
    using Path = std::list<Point>;
    std::list<Path> paths;
    CGAL::snap_rounding_2<Traits>(input.begin(),input.end(),paths,Kernel::FT(pixel_size),iterated,integer_grid);
    if (paths.size() != input.size())
        throw std::runtime_error("CGAL returned an unexpected number of rounded segments");
    RoundedVertices coordinates;
    std::vector<Matrix> result;
    for (const auto& path : paths) {
        if (path.empty()) throw std::runtime_error("CGAL returned an empty rounded segment");
        Matrix out(path.size(),2);
        Eigen::Index i = 0;
        for (const auto& p : path) {
            const auto [x,y] = coordinates(p);
            out.row(i++) << x,y;
        }
        result.push_back(std::move(out));
    }
    return result;
}
}

NB_MODULE(_snap_rounding, m)
{
    m.def("snap", &snap, "segments"_a, "pixel_size"_a, "iterated"_a, "integer_grid"_a = false, nb::call_guard<nb::gil_scoped_release>());
}
