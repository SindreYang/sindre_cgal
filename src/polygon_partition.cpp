// 用原生单调/凸分区切分简单多边形，仅返回原始顶点行号。
#include "planar_polygons.h"
#include <CGAL/Partition_traits_2.h>
#include <CGAL/is_y_monotone_2.h>
#include <CGAL/partition_2.h>
#include <CGAL/partition_is_valid_2.h>
#include <nanobind/stl/vector.h>
#include <limits>
#include <list>
#include <map>

namespace {
using namespace planar;
using Traits = CGAL::Partition_traits_2<Kernel>;
using P = Kernel::Point_2;
using Poly = Traits::Polygon_2;

// 读取现有闭环约定，再用 CGAL 精确谓词判断纵向单调性。
bool is_y_monotone(const Matrix& rows)
{
    auto ring = read_ring(rows);
    if (!ring.is_simple() || ring.orientation() == CGAL::COLLINEAR)
        throw std::invalid_argument("Expected a simple ring with nonzero area");
    if (ring.is_clockwise_oriented()) ring.reverse_orientation();
    return CGAL::is_y_monotone_2(ring.vertices_begin(), ring.vertices_end(), Traits{});
}

std::vector<Eigen::VectorXi> partition(const Matrix& rows, int method)
{
    if (rows.rows() > std::numeric_limits<int>::max())
        throw std::invalid_argument("Polygon index exceeds int32 capacity");
    auto ring = read_ring(rows);
    if (!ring.is_simple() || ring.orientation() == CGAL::COLLINEAR)
        throw std::invalid_argument("Expected a simple ring with nonzero area");
    if (ring.is_clockwise_oriented()) ring.reverse_orientation();

    std::map<P,int,Kernel::Less_xy_2> index;
    for (Eigen::Index i = 0; i < rows.rows(); ++i)
        index.emplace(P(rows(i,0), rows(i,1)), static_cast<int>(i));

    std::list<Poly> parts;
    const auto a = ring.vertices_begin(), b = ring.vertices_end();
    if (method == 0) CGAL::y_monotone_partition_2(a,b,std::back_inserter(parts),Traits{});
    else if (method == 1) CGAL::approx_convex_partition_2(a,b,std::back_inserter(parts),Traits{});
    else if (method == 2) CGAL::greene_approx_convex_partition_2(a,b,std::back_inserter(parts),Traits{});
    else if (method == 3) CGAL::optimal_convex_partition_2(a,b,std::back_inserter(parts),Traits{});
    else throw std::invalid_argument("Unknown polygon partition method");

    if (!CGAL::partition_is_valid_2(a,b,parts.begin(),parts.end()))
        throw std::runtime_error("CGAL returned an invalid polygon partition");
    std::vector<Eigen::VectorXi> result;
    for (const auto& part : parts) {
        Eigen::VectorXi ids(part.size());
        Eigen::Index i = 0;
        for (const auto& point : part) ids(i++) = index.at(point);
        result.push_back(std::move(ids));
    }
    return result;
}
}

NB_MODULE(_polygon_partition, m)
{
    m.def("is_y_monotone", &is_y_monotone, "ring"_a, nb::call_guard<nb::gil_scoped_release>());
    m.def("partition", &partition, "ring"_a, "method"_a, nb::call_guard<nb::gil_scoped_release>());
}
