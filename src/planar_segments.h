// 扫描线与像素舍入共用的精确二维线段转换。
#pragma once
#include "planar_polygons.h"
#include <map>
#include <utility>

namespace planar {
using Point = Kernel::Point_2;
using Segment = Kernel::Segment_2;

inline std::vector<Segment> read_segments(const Matrix& rows)
{
    if (rows.cols() != 4 || !rows.allFinite())
        throw std::invalid_argument("Expected finite planar endpoint pairs");
    std::vector<Segment> result;
    result.reserve(rows.rows());
    for (Eigen::Index i = 0; i < rows.rows(); ++i) {
        const Point a(rows(i,0),rows(i,1)), b(rows(i,2),rows(i,3));
        if (a == b) throw std::invalid_argument("Zero length segment");
        result.emplace_back(a,b);
    }
    return result;
}

class RoundedVertices
{
    std::map<std::pair<double,double>, Point> exact_;
public:
    std::pair<double,double> operator()(const Point& p)
    {
        const std::pair<double,double> value(CGAL::to_double(p.x()), CGAL::to_double(p.y()));
        if (!std::isfinite(value.first) || !std::isfinite(value.second))
            throw std::overflow_error("Geometry exceeds float64 range");
        const auto [it, inserted] = exact_.emplace(value,p);
        if (!inserted && it->second != p)
            throw std::overflow_error("Distinct vertices coincide at float64 precision");
        return value;
    }
};
}
