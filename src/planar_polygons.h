// 公用二维轮廓表示：分量是 [外环, 孔1, ...]，每个环为 Nx2。
#pragma once
#include "compas.h"
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Polygon_2.h>
#include <CGAL/Polygon_with_holes_2.h>
#include <cmath>
#include <stdexcept>

namespace planar {
using Kernel = CGAL::Exact_predicates_exact_constructions_kernel;
using Matrix = compas::RowMatrixXd;
using Ring = CGAL::Polygon_2<Kernel>;
using Region = CGAL::Polygon_with_holes_2<Kernel>;
using RegionRows = std::vector<Matrix>;
using RegionSetRows = std::vector<RegionRows>;

inline Ring read_ring(const Matrix& rows)
{
    if (rows.cols() != 2 || rows.rows() < 3 || !rows.allFinite()) {
        throw std::invalid_argument("Expected a finite Nx2 ring with at least three vertices");
    }
    Ring ring;
    for (Eigen::Index i = 0; i < rows.rows(); ++i) {
        const Kernel::Point_2 point(rows(i,0), rows(i,1));
        if (ring.is_empty() || point != ring[ring.size() - 1]) ring.push_back(point);
    }
    if (ring.size() > 1 && ring[0] == ring[ring.size() - 1]) ring.erase(ring.vertices_end() - 1);
    if (ring.size() < 3) throw std::invalid_argument("Ring collapses to fewer than three vertices");
    return ring;
}

inline Matrix write_ring(const Ring& ring)
{
    Matrix rows(ring.size(), 2);
    Eigen::Index i = 0;
    for (const auto& p : ring) {
        rows.row(i++) << CGAL::to_double(p.x()), CGAL::to_double(p.y());
    }
    if (!rows.allFinite()) throw std::overflow_error("Polygon output is not finite");
    for (Eigen::Index i = 0; i < rows.rows(); ++i) {
        if ((rows.row(i).array() == rows.row((i + 1) % rows.rows()).array()).all()) {
            throw std::overflow_error("An output edge collapsed at float64 precision");
        }
    }
    return rows;
}

template<class Regions> RegionSetRows write_regions(const Regions& polygons)
{
    RegionSetRows result;
    for (const auto& p : polygons) {
        if (p.is_unbounded()) throw std::runtime_error("Unexpected unbounded polygon");
        RegionRows rows{write_ring(p.outer_boundary())};
        for (auto h = p.holes_begin(); h != p.holes_end(); ++h) rows.push_back(write_ring(*h));
        result.push_back(std::move(rows));
    }
    return result;
}

void bind_repair(nb::module_& m);
} // namespace planar
