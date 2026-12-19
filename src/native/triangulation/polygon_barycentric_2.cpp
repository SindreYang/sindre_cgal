// CGAL 广义重心坐标，按原多边形顶点顺序输出批量插值权重。
#include "compas.h"

#include <CGAL/Barycentric_coordinates_2/Discrete_harmonic_coordinates_2.h>
#include <CGAL/Barycentric_coordinates_2/boundary_coordinates_2.h>
#include <CGAL/Barycentric_coordinates_2/segment_coordinates_2.h>
#include <CGAL/Barycentric_coordinates_2/triangle_coordinates_2.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Barycentric_coordinates_2/Mean_value_coordinates_2.h>
#include <CGAL/Barycentric_coordinates_2/Wachspress_coordinates_2.h>
#include <CGAL/Polygon_2_algorithms.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
namespace BC = CGAL::Barycentric_coordinates;
using Kernel = compas::Kernel;
using Point = Kernel::Point_2;
using Ring = std::vector<Point>;
using Matrix = compas::RowMatrixXd;
using Input = Eigen::Ref<const Matrix>;

BC::Computation_policy_2 unchecked(BC::Computation_policy_2 policy)
{
    return policy==BC::Computation_policy_2::PRECISE_WITH_EDGE_CASES ?
        BC::Computation_policy_2::PRECISE : policy==BC::Computation_policy_2::FAST_WITH_EDGE_CASES ?
        BC::Computation_policy_2::FAST : policy;
}

// 原生策略的数值求解、坐标顺序及域外语义独立。
template<class Coordinates>
Matrix evaluate(const Ring& ring,Input queries,bool reversed,BC::Computation_policy_2 policy,
                bool extrapolate,bool raw)
{
    Coordinates compute(ring,policy), bare(ring,unchecked(policy));
    const Eigen::Index n=static_cast<Eigen::Index>(ring.size());
    Matrix out(queries.rows(),n);
    std::vector<double> row;
    row.reserve(ring.size());
    for (Eigen::Index i=0;i<queries.rows();++i) {
        const Point q(queries(i,0),queries(i,1));
        const auto side=CGAL::bounded_side_2(ring.begin(),ring.end(),q,Kernel());
        const bool exterior=side==CGAL::ON_UNBOUNDED_SIDE;
        if (exterior && !extrapolate && !raw) {
            out.row(i).setConstant((std::numeric_limits<double>::quiet_NaN)());
            continue;
        }
        if ((raw && side!=CGAL::ON_BOUNDED_SIDE) ||
            (side==CGAL::ON_BOUNDARY && policy==unchecked(policy)))
            throw std::invalid_argument("This coordinate mode requires a non-boundary query");
        if (exterior) {
            for (Eigen::Index j=0;j<n;++j)
                if (CGAL::collinear(ring[j],ring[(j+1)%n],q))
                    throw std::invalid_argument("Exterior query lies on a polygon edge supporting line");
        }
        row.clear();
        if (raw) bare.weights(q,std::back_inserter(row));
        else if (exterior) bare(q,std::back_inserter(row));
        else compute(q,std::back_inserter(row));
        if (row.size()!=ring.size()) throw std::runtime_error("CGAL returned incomplete polygon coordinates");
        for (Eigen::Index k=0;k<n;++k) out(i,reversed ? n-1-k : k)=row[k];
        if (!out.row(i).allFinite() || (!raw && std::abs(out.row(i).sum()-1.0)>1e-8))
            throw std::runtime_error("CGAL returned unstable polygon coordinates");
    }
    return out;
}

Matrix polygon_weights(Input polygon, Input queries, const std::string& method, const std::string& policy_name,
                       bool extrapolate,bool raw)
{
    const auto policy = policy_name == "precise" ? BC::Computation_policy_2::PRECISE_WITH_EDGE_CASES
        : policy_name == "fast" ? BC::Computation_policy_2::FAST_WITH_EDGE_CASES
        : policy_name == "precise_unchecked" ? BC::Computation_policy_2::PRECISE
        : policy_name == "fast_unchecked" ? BC::Computation_policy_2::FAST
        : throw std::invalid_argument("Unknown polygon coordinate policy");
    if (raw && policy!=BC::Computation_policy_2::FAST)
        throw std::invalid_argument("Native unnormalized weights require fast_unchecked");
    if (extrapolate && method!="mean_value")
        throw std::invalid_argument("Signed polygon extrapolation is supported only for mean_value");
    const bool mean_value = method == "mean_value";
    const bool wachspress = method == "wachspress";
    if (!mean_value && !wachspress && method != "discrete_harmonic") {
        throw std::invalid_argument("Unknown polygon coordinate method");
    }
    if (polygon.cols() != 2 || queries.cols() != 2 || polygon.rows() < 3 ||
        !polygon.allFinite() || !queries.allFinite()) {
        throw std::invalid_argument("Expected a finite Nx2 polygon and Qx2 queries");
    }
    if (queries.rows() > (std::numeric_limits<Eigen::Index>::max)() / polygon.rows() / static_cast<Eigen::Index>(sizeof(double))) {
        throw std::overflow_error("Polygon coordinate output exceeds the array size limit");
    }
    Ring ring;
    ring.reserve(polygon.rows());
    for (Eigen::Index i = 0; i < polygon.rows(); ++i) {
        ring.emplace_back(polygon(i, 0), polygon(i, 1));
    }
    if (std::set<Point>(ring.begin(), ring.end()).size() != ring.size() ||
        !CGAL::is_simple_2(ring.begin(), ring.end(), Kernel())) {
        throw std::invalid_argument("Expected a simple polygon with distinct vertices");
    }
    const auto orient = CGAL::orientation_2(ring.begin(), ring.end(), Kernel());
    if (orient == CGAL::COLLINEAR) {
        throw std::invalid_argument("Expected a polygon with nonzero area");
    }
    const bool reversed = orient == CGAL::CLOCKWISE;
    if (reversed) {
        std::reverse(ring.begin(), ring.end());
    }
    if (!mean_value) {
        for (std::size_t i = 0, n = ring.size(); i < n; ++i) {
            if (CGAL::orientation(ring[i], ring[(i + 1) % n], ring[(i + 2) % n]) != CGAL::LEFT_TURN) {
                throw std::invalid_argument("This coordinate method requires a strictly convex polygon");
            }
        }
    }

    if (mean_value) {
        return evaluate<BC::Mean_value_coordinates_2<Ring, Kernel>>(ring, queries, reversed, policy, extrapolate, raw);
    }
    if (wachspress) {
        return evaluate<BC::Wachspress_coordinates_2<Ring, Kernel>>(ring, queries, reversed, policy, extrapolate, raw);
    }
    return evaluate<BC::Discrete_harmonic_coordinates_2<Ring, Kernel>>(ring, queries, reversed, policy, extrapolate, raw);
}
// 单形和边界直接用原生坐标公式，内部保留精确有理数。
using Exact=CGAL::Exact_predicates_exact_constructions_kernel;

Matrix simplex(Input vertices,Input queries,int dimension)
{
    if ((dimension!=1 && dimension!=2) || vertices.rows()!=dimension+1 ||
        vertices.cols()!=2 || queries.cols()!=2 || !vertices.allFinite() || !queries.allFinite())
        throw std::invalid_argument("Expected finite simplex vertices and Qx2 query coordinates");
    const Exact::Point_2 a(vertices(0,0),vertices(0,1)),b(vertices(1,0),vertices(1,1));
    const auto c=dimension==2 ? Exact::Point_2(vertices(2,0),vertices(2,1)) : a;
    if (a==b || (dimension==2 && CGAL::collinear(a,b,c)))
        throw std::invalid_argument("Simplex is degenerate");
    Matrix out(queries.rows(),dimension+1);
    for (Eigen::Index i=0;i<queries.rows();++i) {
        const Exact::Point_2 p(queries(i,0),queries(i,1));
        std::array<Exact::FT,3> row;
        if (dimension==2) BC::triangle_coordinates_2(a,b,c,p,row.begin());
        else {
            if (!CGAL::collinear(a,b,p))
                throw std::invalid_argument("Segment coordinate query must lie on its supporting line");
            BC::segment_coordinates_2(a,b,p,row.begin());
        }
        for (int j=0;j<=dimension;++j) out(i,j)=CGAL::to_double(CGAL::exact(row[j]));
    }
    if (!out.allFinite()) throw std::overflow_error("Exact simplex weights exceed float64");
    return out;
}

auto boundary(Input vertices,Input queries)
{
    using P=Exact::Point_2;
    if (vertices.rows()<3 || vertices.cols()!=2 || queries.cols()!=2 ||
        !vertices.allFinite() || !queries.allFinite())
        throw std::invalid_argument("Expected a finite Nx2 polygon and Qx2 queries");
    std::vector<P> ring;
    ring.reserve(vertices.rows());
    for (Eigen::Index i=0;i<vertices.rows();++i) ring.emplace_back(vertices(i,0),vertices(i,1));
    if (std::set<P>(ring.begin(),ring.end()).size()!=ring.size() ||
        !CGAL::is_simple_2(ring.begin(),ring.end(),Exact()) ||
        CGAL::orientation_2(ring.begin(),ring.end(),Exact())==CGAL::COLLINEAR)
        throw std::invalid_argument("Expected a simple polygon with nonzero area");
    Matrix out(queries.rows(),vertices.rows());
    Eigen::VectorXi hit=Eigen::VectorXi::Zero(queries.rows());
    std::vector<Exact::FT> row;
    row.reserve(ring.size());
    for (Eigen::Index i=0;i<queries.rows();++i) {
        const P p(queries(i,0),queries(i,1));
        if (CGAL::bounded_side_2(ring.begin(),ring.end(),p,Exact())!=CGAL::ON_BOUNDARY) {
            out.row(i).setConstant(std::numeric_limits<double>::quiet_NaN());
            continue;
        }
        row.clear();
        const auto solved=BC::boundary_coordinates_2(ring,p,std::back_inserter(row));
        if (!solved.second || row.size()!=ring.size())
            throw std::runtime_error("Native polygon boundary coordinates could not be evaluated");
        hit[i]=1;
        for (Eigen::Index j=0;j<vertices.rows();++j) out(i,j)=CGAL::to_double(CGAL::exact(row[j]));
    }
    return std::make_tuple(std::move(hit),std::move(out));
}
} // namespace

NB_MODULE(_polygon_barycentric_2, m)
{
    using namespace nanobind::literals;
    m.def("weights",&polygon_weights,"polygon"_a,"queries"_a,"method"_a,"policy"_a="precise",
          "extrapolate"_a=false,"raw"_a=false);
    m.def("simplex",&simplex,"vertices"_a,"queries"_a,"dimension"_a,nb::call_guard<nb::gil_scoped_release>());
    m.def("boundary",&boundary,"polygon"_a,"queries"_a,nb::call_guard<nb::gil_scoped_release>());
}
