// Hilbert 与多尺度排序，仅重排原始索引。
#include "compas.h"
#include <CGAL/Simple_cartesian.h>
#include <CGAL/Spatial_sort_traits_adapter_2.h>
#include <CGAL/Spatial_sort_traits_adapter_3.h>
#include <CGAL/hilbert_sort.h>
#include <CGAL/property_map.h>
#include <CGAL/spatial_sort.h>
#include <limits>
#include <numeric>
#include <vector>

namespace {
using K = CGAL::Simple_cartesian<double>;
using Rows = Eigen::Ref<const compas::RowMatrixXd>;

template<class Traits>
void apply(std::vector<std::size_t>& ids,const Traits& traits,bool multiscale,bool middle)
{
    const auto sort = [&](auto policy) {
        if (multiscale) CGAL::spatial_sort(ids.begin(),ids.end(),traits,policy);
        else CGAL::hilbert_sort(ids.begin(),ids.end(),traits,policy);
    };
    if (middle) sort(CGAL::Hilbert_sort_middle_policy());
    else sort(CGAL::Hilbert_sort_median_policy());
}

Eigen::VectorXi get_order(Rows points,bool multiscale,bool middle)
{
    if ((points.cols()!=2 && points.cols()!=3) || !points.allFinite()
        || points.rows() > (std::numeric_limits<int>::max)())
        throw std::invalid_argument("Expected finite Nx2 or Nx3 points in the int32 range");
    if (points.rows() == 0) return Eigen::VectorXi(0);
    // CGAL 的 middle 策略直接用 (min+max)/2，先拒绝可溢出的输入。
    if (middle && points.cwiseAbs().maxCoeff() > (std::numeric_limits<double>::max)()/2)
        throw std::invalid_argument("Coordinate magnitude overflows the middle-pivot policy");
    std::vector<std::size_t> ids(points.rows());
    std::iota(ids.begin(),ids.end(),std::size_t{0});
    if (ids.size()>1 && points.cols()==2) {
        std::vector<K::Point_2> p;
        p.reserve(ids.size());
        for (Eigen::Index i=0;i<points.rows();++i) p.emplace_back(points(i,0),points(i,1));
        using Traits=CGAL::Spatial_sort_traits_adapter_2<K,CGAL::Pointer_property_map<K::Point_2>::type>;
        apply(ids,Traits(CGAL::make_property_map(p)),multiscale,middle);
    } else if (ids.size()>1) {
        std::vector<K::Point_3> p;
        p.reserve(ids.size());
        for (Eigen::Index i=0;i<points.rows();++i) p.emplace_back(points(i,0),points(i,1),points(i,2));
        using Traits=CGAL::Spatial_sort_traits_adapter_3<K,CGAL::Pointer_property_map<K::Point_3>::type>;
        apply(ids,Traits(CGAL::make_property_map(p)),multiscale,middle);
    }
    Eigen::VectorXi order(ids.size());
    for (std::size_t i=0;i<ids.size();++i) order(i)=static_cast<int>(ids[i]);
    return order;
}
}

NB_MODULE(_spatial_sorting,m) {
    m.def("get_order",&get_order,nb::call_guard<nb::gil_scoped_release>());
}
