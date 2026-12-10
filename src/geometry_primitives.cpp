// 批量精确谓词、最小包围与三维线面拟合。
#include "compas.h"
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Min_circle_2.h>
#include <CGAL/Min_circle_2_traits_2.h>
#include <CGAL/Min_sphere_of_spheres_d.h>
#include <CGAL/Min_sphere_of_points_d_traits_3.h>
#include <CGAL/convex_hull_2.h>
#include <CGAL/linear_least_squares_fitting_3.h>
#include <CGAL/min_quadrilateral_2.h>
#include <algorithm>
#include <cmath>
#include <iterator>
#include <stdexcept>
#include <tuple>

namespace {
using E = CGAL::Exact_predicates_exact_constructions_kernel;
using K = compas::Kernel;
using Matrix = compas::RowMatrixXd;
using Rows = Eigen::Ref<const Matrix>;

void check(Rows x, int cols, int rows)
{
    if (x.cols() != cols || x.rows() < rows || !x.allFinite())
        throw std::invalid_argument("Expected finite coordinates with the required dimension and point count");
}

Eigen::VectorXi predicate(Rows x, int dim, bool ball)
{
    if (dim != 2 && dim != 3) throw std::invalid_argument("Expected dimension 2 or 3");
    check(x, (dim + 1 + int(ball)) * dim, 0);
    Eigen::VectorXi out(x.rows());
    for (Eigen::Index i = 0; i < x.rows(); ++i) {
        if (dim == 2) {
            const E::Point_2 a(x(i,0), x(i,1)), b(x(i,2), x(i,3)), c(x(i,4), x(i,5));
            const auto sign = CGAL::orientation(a,b,c);
            if (ball && sign == CGAL::COLLINEAR) throw std::invalid_argument("Circle defining points are collinear");
            out[i] = ball ? int(CGAL::side_of_bounded_circle(a,b,c,E::Point_2(x(i,6),x(i,7)))) : int(sign);
        } else {
            const E::Point_3 a(x(i,0),x(i,1),x(i,2)), b(x(i,3),x(i,4),x(i,5)),
                             c(x(i,6),x(i,7),x(i,8)), d(x(i,9),x(i,10),x(i,11));
            const auto sign = CGAL::orientation(a,b,c,d);
            if (ball && sign == CGAL::COPLANAR) throw std::invalid_argument("Sphere defining points are coplanar");
            out[i] = ball ? int(CGAL::side_of_bounded_sphere(a,b,c,d,E::Point_3(x(i,12),x(i,13),x(i,14)))) : int(sign);
        }
    }
    return out;
}

using Ball = std::tuple<Eigen::VectorXd,double>;
Ball circle(Rows x)
{
    check(x, 2, 1);
    std::vector<E::Point_2> p;
    for (Eigen::Index i = 0; i < x.rows(); ++i) p.emplace_back(x(i,0),x(i,1));
    CGAL::Min_circle_2<CGAL::Min_circle_2_traits_2<E>> result(p.begin(),p.end(),true);
    const auto& c = result.circle().center();
    Eigen::VectorXd center(2);
    center << CGAL::to_double(c.x()), CGAL::to_double(c.y());
    if (!center.allFinite()) throw std::runtime_error("Minimum circle center exceeds float64 range");
    // 用实际转换后的中心复查包围半径，避免精确半径平方转 double 时溢出。
    double radius = 0;
    for (Eigen::Index i = 0; i < x.rows(); ++i)
        radius = (std::max)(radius, std::hypot(x(i,0)-center[0], x(i,1)-center[1]));
    if (!std::isfinite(radius)) throw std::runtime_error("Minimum circle radius exceeds float64 range");
    return {std::move(center),radius};
}

Ball sphere(Rows x)
{
    check(x, 3, 1);
    if (x.cwiseAbs().maxCoeff() > 1e140) throw std::invalid_argument("Coordinates exceed safe floating sphere scale");
    std::vector<K::Point_3> p;
    for (Eigen::Index i = 0; i < x.rows(); ++i) p.emplace_back(x(i,0),x(i,1),x(i,2));
    using Traits = CGAL::Min_sphere_of_points_d_traits_3<K,double>;
    CGAL::Min_sphere_of_spheres_d<Traits> result(p.begin(),p.end());
    const auto c = result.center_cartesian_begin();
    Eigen::VectorXd center(3);
    center << *c, *std::next(c), *std::next(c,2);
    double r = result.radius();
    if (!center.allFinite() || !std::isfinite(r) || r < 0)
        throw std::runtime_error("CGAL returned an invalid sphere");
    for (Eigen::Index i = 0; i < x.rows(); ++i)
        r = (std::max)(r, std::hypot(x(i,0)-center[0], x(i,1)-center[1], x(i,2)-center[2]));
    return {std::move(center),r};
}

Matrix rectangle(Rows x)
{
    check(x, 2, 3);
    std::vector<E::Point_2> p,h,r;
    for (Eigen::Index i = 0; i < x.rows(); ++i) p.emplace_back(x(i,0),x(i,1));
    CGAL::convex_hull_2(p.begin(),p.end(),std::back_inserter(h));
    if (h.size() < 3) throw std::invalid_argument("Minimum rectangle requires a noncollinear convex hull");
    CGAL::min_rectangle_2(h.begin(),h.end(),std::back_inserter(r));
    if (r.size() != 4) throw std::runtime_error("Expected four rectangle corners");
    Matrix out(4,2);
    for (int i = 0; i < 4; ++i) out.row(i) << CGAL::to_double(r[i].x()),CGAL::to_double(r[i].y());
    if (!out.allFinite()) throw std::runtime_error("Minimum rectangle exceeds float64 output range");
    for (int i = 0; i < 4; ++i)
        if ((out.row(i)-out.row((i+1)%4)).isZero(0))
            throw std::runtime_error("Rectangle corners collapse on conversion to float64");
    return out;
}

// 返回质心、单位方向（平面时为法向）及 CGAL 拟合质量。
std::tuple<Eigen::VectorXd,Eigen::VectorXd,double> fit(Rows x, bool plane)
{
    check(x,3,plane ? 3 : 2);
    if (x.cwiseAbs().maxCoeff() > 1e140) throw std::invalid_argument("Coordinates exceed safe least-squares scale");
    std::vector<K::Point_3> p;
    for (Eigen::Index i = 0; i < x.rows(); ++i) p.emplace_back(x(i,0),x(i,1),x(i,2));
    const auto b = std::find_if(p.cbegin()+1,p.cend(),[&](const auto& q){return q != p[0];});
    if (b == p.cend() || (plane && std::all_of(b+1,p.cend(),[&](const auto& q){return CGAL::collinear(p[0],*b,q); })))
        throw std::invalid_argument("Insufficient affine dimension for the fit");
    K::Point_3 centroid;
    K::Vector_3 direction;
    double quality;
    if (plane) {
        K::Plane_3 obj;
        quality = CGAL::linear_least_squares_fitting_3(p.begin(),p.end(),obj,centroid,CGAL::Dimension_tag<0>());
        direction = obj.orthogonal_vector();
    } else {
        K::Line_3 obj;
        quality = CGAL::linear_least_squares_fitting_3(p.begin(),p.end(),obj,centroid,CGAL::Dimension_tag<0>());
        direction = obj.to_vector();
    }
    Eigen::VectorXd c(3),d(3);
    c << centroid.x(),centroid.y(),centroid.z();
    d << direction.x(),direction.y(),direction.z();
    const double norm = d.stableNorm();
    if (!c.allFinite() || !std::isfinite(norm) || norm == 0 || !std::isfinite(quality))
        throw std::runtime_error("CGAL least-squares result is not finite");
    d /= norm;
    return {std::move(c),std::move(d),quality};
}
}

NB_MODULE(_geometry_primitives,m)
{
    m.def("predicate",&predicate);
    m.def("circle",&circle);
    m.def("sphere",&sphere);
    m.def("rectangle",&rectangle);
    m.def("fit",&fit);
}
