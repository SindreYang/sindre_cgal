// CGAL Polygon_2 的精确二维凸包、闭环诊断、有界侧和有向侧分类。
#include "planar_polygons.h"
#include <CGAL/convex_hull_2.h>
#include <algorithm>
#include <cmath>
#include <iterator>
#include <map>
#include <vector>
#include <limits>
#include <stdexcept>
#include <tuple>

namespace {
using planar::Kernel;
using planar::Matrix;

auto properties(const Matrix& ring_rows)
{
    const auto ring=planar::read_ring(ring_rows);
    if (!ring.is_simple())
        return std::make_tuple(false,false,std::numeric_limits<double>::quiet_NaN(),0);
    const auto exact_area=ring.area();
    const auto orientation=ring.orientation();
    const double area=CGAL::to_double(CGAL::exact(exact_area));
    if (!std::isfinite(area) || (area==0. && orientation!=CGAL::COLLINEAR))
        throw std::overflow_error("Signed polygon area is not representable as nonzero float64");
    const int winding=orientation==CGAL::COUNTERCLOCKWISE ? 1
                     : (orientation==CGAL::CLOCKWISE ? -1 : 0);
    return std::make_tuple(true,ring.is_convex(),area,winding);
}

Eigen::Matrix<Eigen::Index,Eigen::Dynamic,1> hull_indices(const Matrix& rows)
{
    if (rows.cols()!=2 || !rows.allFinite())
        throw std::invalid_argument("Expected finite (N,2) coordinate rows");
    using Point=Kernel::Point_2;
    const auto less=Kernel().less_xy_2_object();
    std::map<Point,Eigen::Index,Kernel::Less_xy_2> first_index(less);
    for (Eigen::Index i=0;i<rows.rows();++i)
        first_index.try_emplace(Point(rows(i,0),rows(i,1)),i);
    std::vector<Point> points,hull;
    points.reserve(first_index.size());
    for (const auto& row : first_index)
        points.push_back(row.first);
    CGAL::convex_hull_2(points.begin(),points.end(),std::back_inserter(hull));
    if (!hull.empty())
        std::rotate(hull.begin(),std::min_element(hull.begin(),hull.end(),less),hull.end());
    Eigen::Matrix<Eigen::Index,Eigen::Dynamic,1> output(hull.size());
    for (std::size_t i=0;i<hull.size();++i)
        output(i)=first_index.at(hull[i]);
    return output;
}

Eigen::VectorXi classify(const Matrix& ring_rows,const Matrix& query,bool oriented)
{
    if (query.cols()!=2 || !query.allFinite())
        throw std::invalid_argument("Expected finite (Q,2) query points");
    const auto ring=planar::read_ring(ring_rows);
    if (!ring.is_simple())
        throw std::invalid_argument("Polygon point classification requires a simple nonzero-area ring");
    const auto orientation=ring.orientation();
    if (orientation==CGAL::COLLINEAR)
        throw std::invalid_argument("Polygon point classification requires a simple nonzero-area ring");
    // 与 CGAL::oriented_side_2 相同，但每个闭环只计算一次方向。
    const int sign=oriented && orientation==CGAL::CLOCKWISE ? -1 : 1;
    Eigen::VectorXi result(query.rows());
    for (Eigen::Index i=0;i<query.rows();++i) {
        const auto side=ring.bounded_side(Kernel::Point_2(query(i,0),query(i,1)));
        result(i)=side==CGAL::ON_BOUNDED_SIDE ? sign : (side==CGAL::ON_BOUNDARY ? 0 : -sign);
    }
    return result;
}
}
NB_MODULE(_polygon_queries,m)
{
    m.def("hull_indices",&hull_indices,nb::call_guard<nb::gil_scoped_release>());
    m.def("properties",&properties,nb::call_guard<nb::gil_scoped_release>());
    m.def("classify",&classify,nb::arg("ring_rows"),nb::arg("query"),nb::kw_only(),
          nb::arg("oriented")=false,nb::call_guard<nb::gil_scoped_release>());
}
