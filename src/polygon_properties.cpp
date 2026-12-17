// CGAL Polygon_2 极点源行、循环比较，以及直接在三维点上使用轴平面投影 traits。
#include "compas.h"
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Polygon_2.h>
#include <CGAL/Projection_traits_xy_3.h>
#include <CGAL/Projection_traits_xz_3.h>
#include <CGAL/Projection_traits_yz_3.h>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <limits>
#include <set>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <vector>

namespace {
using K=CGAL::Exact_predicates_exact_constructions_kernel;
using Rows=Eigen::Ref<const compas::RowMatrixXd>;
using Id=std::int64_t;
using Ids=Eigen::Matrix<Id,1,4>;

template<class Traits>
inline constexpr int columns=std::is_same_v<Traits,K> ? 2 : 3;

template<class Traits>
typename Traits::Point_2 get_point(const Rows& rows,Eigen::Index i)
{
    if constexpr (columns<Traits> == 2) return {rows(i,0),rows(i,1)};
    else return {rows(i,0),rows(i,1),rows(i,2)};
}

template<class Traits>
struct Ring {
    CGAL::Polygon_2<Traits> polygon;
    std::vector<Id> rows;

    Ring(const Rows& input,std::size_t minimum=3)
    {
        if (input.cols()!=columns<Traits> || !input.allFinite()
            || input.rows()>30'000'000)
            throw std::invalid_argument("Expected finite polygon coordinates of the requested dimension (at most 30 million rows)");

        const auto equal=Traits().equal_2_object();
        for (Eigen::Index i=0;i<input.rows();++i) {
            auto p=get_point<Traits>(input,i);
            if (polygon.size()==0 || !equal(polygon[polygon.size()-1],p)) {
                polygon.push_back(p);
                rows.push_back(i);
            }
        }
        if (polygon.size()>1 && equal(polygon[0],polygon[polygon.size()-1])) {
            polygon.erase(polygon.vertices_end()-1);
            rows.pop_back();
        }
        if (polygon.size()<minimum)
            throw std::invalid_argument("Polygon ring contains too few distinct consecutive coordinates");
    }

    void check_unique() const
    {
        // CGAL operator== 从首个匹配开始。禁止非相邻重复，避免存在多个起点时误判。
        using P=typename Traits::Point_2;
        const auto less=Traits().less_xy_2_object();
        const std::set<P,typename Traits::Less_xy_2> unique(
            polygon.vertices_begin(),polygon.vertices_end(),less);
        if (unique.size()!=polygon.size())
            throw std::invalid_argument("Cyclic equality requires no nonconsecutive duplicate vertices");
    }
};

template<class Callable>
auto dispatch(int projection,Callable apply)
{
    switch (projection) {
        case 0: return apply(K{});
        case 1: return apply(CGAL::Projection_traits_xy_3<K>{});
        case 2: return apply(CGAL::Projection_traits_xz_3<K>{});
        case 3: return apply(CGAL::Projection_traits_yz_3<K>{});
        default: throw std::invalid_argument("Projection must be xy, xz or yz");
    }
}

Ids get_extrema(const Rows& points,int projection)
{
    return dispatch(projection,[&]<class Traits>(const Traits&) {
        const Ring<Traits> ring(points,1);
        const auto& polygon=ring.polygon;
        const auto begin=polygon.vertices_begin();
        Ids ids;
        ids << ring.rows.at(std::distance(begin,polygon.left_vertex())),
               ring.rows.at(std::distance(begin,polygon.right_vertex())),
               ring.rows.at(std::distance(begin,polygon.top_vertex())),
               ring.rows.at(std::distance(begin,polygon.bottom_vertex()));
        return ids;
    });
}

bool rings_equal(const Rows& a,const Rows& b,int projection)
{
    return dispatch(projection,[&]<class Traits>(const Traits&) {
        const Ring<Traits> first(a,0),second(b,0);
        first.check_unique();
        second.check_unique();
        return first.polygon==second.polygon;
    });
}

auto projected_properties(const Rows& rows,int projection)
{
    if (projection==0) throw std::invalid_argument("A projected polygon needs a 3D input and an axis plane");
    return dispatch(projection,[&]<class Traits>(const Traits&) {
        const Ring<Traits> ring(rows);
        const auto& polygon=ring.polygon;
        if (!polygon.is_simple())
            return std::make_tuple(false,false,std::numeric_limits<double>::quiet_NaN(),0);

        const auto signed_area=polygon.area();
        const auto orientation=polygon.orientation();
        const double area=CGAL::to_double(CGAL::exact(signed_area));
        if (!std::isfinite(area) || (area==0. && orientation!=CGAL::COLLINEAR))
            throw std::overflow_error("Projected polygon area is not representable as float64");
        const int sign=orientation==CGAL::COUNTERCLOCKWISE ? 1
                       : orientation==CGAL::CLOCKWISE ? -1 : 0;
        return std::make_tuple(true,polygon.is_convex(),area,sign);
    });
}

Eigen::VectorXi classify_projected(const Rows& rows,const Rows& query,int projection,bool oriented)
{
    if (projection==0) throw std::invalid_argument("A projected polygon needs a 3D input and an axis plane");
    return dispatch(projection,[&]<class Traits>(const Traits& traits) {
        const Ring<Traits> ring(rows);
        const auto& polygon=ring.polygon;
        if (query.cols()!=columns<Traits> || !query.allFinite() || query.rows()>30'000'000)
            throw std::invalid_argument("Expected finite (Q,3) points with at most 30 million rows");
        if (!polygon.is_simple())
            throw std::invalid_argument("Projected point classification requires a simple nonzero-area ring");
        const auto orientation=polygon.orientation();
        if (orientation==CGAL::COLLINEAR)
            throw std::invalid_argument("Projected point classification requires a simple nonzero-area ring");
        const int sign=oriented && orientation==CGAL::CLOCKWISE ? -1 : 1;
        Eigen::VectorXi result(query.rows());
        for (Eigen::Index i=0;i<query.rows();++i) {
            const auto side=CGAL::bounded_side_2(polygon.vertices_begin(),polygon.vertices_end(),
                                                 get_point<Traits>(query,i),traits);
            result(i)=side==CGAL::ON_BOUNDED_SIDE ? sign : side==CGAL::ON_BOUNDARY ? 0 : -sign;
        }
        return result;
    });
}
}

NB_MODULE(_polygon_properties,m)
{
    m.def("extreme_indices",&get_extrema,nb::call_guard<nb::gil_scoped_release>());
    m.def("rings_equal",&rings_equal,nb::call_guard<nb::gil_scoped_release>());
    m.def("projected_properties",&projected_properties,nb::call_guard<nb::gil_scoped_release>());
    m.def("classify_projected",&classify_projected,nb::call_guard<nb::gil_scoped_release>());
}
