// CGAL Polygon_2 的精确二维闭环诊断及有界侧分类。
#include "planar_polygons.h"
#include <cmath>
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

Eigen::VectorXi classify(const Matrix& ring_rows,const Matrix& query)
{
    if (query.cols()!=2 || !query.allFinite())
        throw std::invalid_argument("Expected finite (Q,2) query points");
    const auto ring=planar::read_ring(ring_rows);
    if (!ring.is_simple() || ring.orientation()==CGAL::COLLINEAR)
        throw std::invalid_argument("Polygon point classification requires a simple nonzero-area ring");
    Eigen::VectorXi result(query.rows());
    for (Eigen::Index i=0;i<query.rows();++i) {
        const auto side=ring.bounded_side(Kernel::Point_2(query(i,0),query(i,1)));
        result(i)=side==CGAL::ON_BOUNDED_SIDE ? 1 : (side==CGAL::ON_BOUNDARY ? 0 : -1);
    }
    return result;
}
}
NB_MODULE(_polygon_queries,m)
{
    m.def("properties",&properties,nb::call_guard<nb::gil_scoped_release>());
    m.def("classify",&classify,nb::call_guard<nb::gil_scoped_release>());
}
