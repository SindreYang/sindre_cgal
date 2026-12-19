// Nef_S2 单次闭凸球面多边形求交，原生球图必须通过独立齐次整数认证。
#include "compas.h"

#include <CGAL/Exact_integer.h>
#include <CGAL/Homogeneous.h>
#include <CGAL/Nef_polyhedron_S2.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/vector.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

using Z = CGAL::Exact_integer;
using K = CGAL::Homogeneous<Z>;
using Nef = CGAL::Nef_polyhedron_S2<K>;
using P = std::array<Z, 3>;
using Ring = std::vector<P>;
using VRef = Eigen::Ref<const compas::RowMatrixXd>;
using Encoded = std::vector<std::array<std::string, 3>>;

P cross(const P& a, const P& b)
{
    return {Z(a[1] * b[2] - a[2] * b[1]), Z(a[2] * b[0] - a[0] * b[2]), Z(a[0] * b[1] - a[1] * b[0])};
}

Z dot(const P& a, const P& b)
{
    return Z(a[0] * b[0] + a[1] * b[1] + a[2] * b[2]);
}

P negated(const P& p) { return {Z(-p[0]), Z(-p[1]), Z(-p[2])}; }

Z absolute(Z x) { return x < 0 ? Z(-x) : x; }

Z gcd(Z a, Z b)
{
    while (b != 0) {
        Z r(a % b);
        a = std::move(b);
        b = std::move(r);
    }
    return a;
}

P primitive(P p)
{
    const Z d = gcd(gcd(absolute(p[0]), absolute(p[1])), absolute(p[2]));
    if (d == 0) throw std::runtime_error("Unexpected zero spherical direction");
    for (auto& x : p) x /= d;
    return p;
}

Z pow2(unsigned n)
{
    Z out(1), base(2);
    while (n) {
        if (n & 1) out *= base;
        n >>= 1;
        if (n) base *= base;
    }
    return out;
}

P from_double(VRef field, Eigen::Index i)
{
    static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559
                  && std::numeric_limits<double>::digits == 53);
    std::array<std::int64_t, 3> mantissa{0, 0, 0};
    std::array<int, 3> exponents{0, 0, 0};
    int minimum = (std::numeric_limits<int>::max)();
    for (int j = 0; j < 3; ++j) {
        const double x = field(i, j);
        if (x == 0.0) continue;
        int e = 0;
        const auto f = std::frexp(x, &e);
        auto m = static_cast<std::int64_t>(std::ldexp(f, 53));
        e -= 53;
        while (m % 2 == 0) {
            m /= 2;
            ++e;
        }
        mantissa[j] = m;
        exponents[j] = e;
        minimum = (std::min)(minimum, e);
    }
    P out{Z(0), Z(0), Z(0)};
    for (int j = 0; j < 3; ++j)
        if (mantissa[j]) out[j] = Z(mantissa[j]) * pow2(static_cast<unsigned>(exponents[j] - minimum));
    return primitive(std::move(out));
}

Nef::Sphere_point point(const P& p) { return {p[0], p[1], p[2]}; }

P from_native(const Nef::Sphere_point& p)
{
    P row{p.hx(), p.hy(), p.hz()};
    if (p.hw() < 0) row = negated(row);
    return primitive(std::move(row));
}

Ring prepare(VRef v, Ring& normals)
{
    if (v.cols() != 3 || v.rows() < 3 || v.rows() > 32 || !v.allFinite() || (v.col(2).array() <= 0.).any())
        throw std::invalid_argument("Expected 3 to 32 finite directions in the open z-positive hemisphere");
    Ring ring;
    for (Eigen::Index i = 0; i < v.rows(); ++i) ring.push_back(from_double(v, i));
    for (std::size_t i = 0; i < ring.size(); ++i) {
        const auto j = (i + 1) % ring.size();
        const auto n = cross(ring[i], ring[j]);
        for (std::size_t k = 0; k < ring.size(); ++k)
            if (k != i && k != j && dot(n, ring[k]) <= 0)
                throw std::invalid_argument("Expected a simple strictly convex counterclockwise spherical ring");
        normals.push_back(primitive(n));
    }
    return ring;
}

Nef build_region(const Ring& ring)
{
    std::vector<Nef::Sphere_segment> boundary;
    for (std::size_t i = 0; i < ring.size(); ++i)
        boundary.emplace_back(point(ring[i]), point(ring[(i + 1) % ring.size()]));
    return Nef(boundary.begin(), boundary.end(), Nef::INCLUDED);
}

bool inside(const Ring& normals, const P& p)
{
    return std::all_of(normals.begin(), normals.end(), [&](const P& n) { return dot(n, p) >= 0; });
}

Ring independent_extremes(const Ring& normals)
{
    // 上半球中心投影把大圆弧变成直线段。有限凸域的顶点是两约束的交点。
    // 此步骤不接触 Nef 的叠置或点定位；预期是极点集合而非替代的返回曲线。
    Ring result;
    for (std::size_t i = 0; i < normals.size(); ++i) {
        for (std::size_t j = i + 1; j < normals.size(); ++j) {
            auto p = cross(normals[i], normals[j]);
            if (p[2] == 0) continue;
            if (p[2] < 0) p = negated(p);
            if (!inside(normals, p)) continue;
            p = primitive(std::move(p));
            if (std::find(result.begin(), result.end(), p) == result.end())
                result.push_back(std::move(p));
        }
    }
    return result;
}

[[noreturn]] void invalid_result()
{
    throw std::runtime_error("CGAL Nef_S2 output disagrees with the exact convex spherical intersection certificate");
}

Ring validated_ring(const Nef& n, const Ring& expected, const Ring& normals)
{
    if (n.number_of_sfaces() != 2 || n.number_of_svertices() != expected.size()
        || n.number_of_shalfedges() != expected.size() * 2 || n.number_of_shalfloops() != 0)
        invalid_result();
    P inner{Z(0), Z(0), Z(0)};
    for (const auto& row : expected)
        for (int j = 0; j < 3; ++j) inner[j] += row[j];
    if (std::any_of(normals.begin(), normals.end(), [&](const P& normal) { return dot(normal, inner) <= 0; }))
        invalid_result();

    Nef::SHalfedge_const_handle start;
    for (auto h = n.shalfedges_begin(); h != n.shalfedges_end(); ++h) {
        if (!h->mark() || !h->source()->mark() || !h->target()->mark()
            || h->incident_sface()->mark() == h->twin()->incident_sface()->mark())
            invalid_result();
        if (h->incident_sface()->mark()) start = h;
    }
    if (start == Nef::SHalfedge_const_handle()) invalid_result();
    Ring actual;
    const auto selected = start->incident_sface();
    auto edge = start;
    do {
        if (actual.size() >= expected.size() || edge->incident_sface() != selected)
            invalid_result();
        auto a = from_native(edge->source()->point());
        const auto b = from_native(edge->target()->point());
        const auto plane = cross(a, b);
        if (dot(plane, inner) <= 0 || std::find(expected.begin(), expected.end(), a) == expected.end()
            || std::find(actual.begin(), actual.end(), a) != actual.end()
            || !std::any_of(normals.begin(), normals.end(),
                            [&](const auto& x) { return dot(x, a) == 0 && dot(x, b) == 0; })
            || edge->circle() != Nef::Sphere_segment(point(a), point(b)).sphere_circle())
            invalid_result();
        actual.push_back(std::move(a));
        if (edge->target() != edge->snext()->source()) invalid_result();
        edge = edge->snext();
    } while (edge != start);
    if (actual.size() != expected.size() || !n.contains(n.locate(point(inner)))
        || n.contains(n.locate(point(negated(inner)))))
        invalid_result();
    std::rotate(actual.begin(), std::min_element(actual.begin(), actual.end()), actual.end());
    return actual;
}

Encoded intersect(VRef left, VRef right)
{
    Ring normals;
    const auto a = prepare(left, normals), b = prepare(right, normals);
    const auto expected = independent_extremes(normals);
    if (!expected.empty()) {
        const auto full = expected.size() >= 3 && std::any_of(expected.begin() + 2, expected.end(),
            [&](const P& x) { return dot(cross(expected[0], expected[1]), x) != 0; });
        if (!full)
            throw std::invalid_argument("Boundary-only spherical contacts are outside this intersection contract");
    }
    const auto result = build_region(a).intersection(build_region(b));
    if (expected.empty()) {
        if (!result.is_empty()) invalid_result();
        return {};
    }
    const auto ring = validated_ring(result, expected, normals);
    Encoded out;
    for (const auto& v : ring) {
        auto& row = out.emplace_back();
        for (int j = 0; j < 3; ++j) {
            std::ostringstream str;
            str << v[j];
            row[j] = str.str();
        }
    }
    return out;
}

} // namespace

NB_MODULE(_convex_spherical_intersection, m)
{
    m.def("intersect", &intersect, "left"_a, "right"_a, nb::call_guard<nb::gil_scoped_release>());
}
