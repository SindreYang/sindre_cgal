// Hilbert 与多尺度排序，仅重排原始索引。
#include "compas.h"
#include <CGAL/Cartesian_d.h>
#include <CGAL/Hilbert_sort_on_sphere_3.h>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/Spatial_sort_traits_adapter_2.h>
#include <CGAL/Spatial_sort_traits_adapter_3.h>
#include <CGAL/Spatial_sort_traits_adapter_d.h>
#include <CGAL/hilbert_sort.h>
#include <CGAL/property_map.h>
#include <CGAL/spatial_sort.h>
#include <cmath>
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

// Configured sorting keeps the original two/three-dimensional fast path.
struct Parameters {
    int leaf;
    int phase;
    double ratio;
};

Parameters parameters(Eigen::Index count, bool multiscale, int leaf, int phase, double ratio,
                      int default_leaf, int default_phase, double default_ratio)
{
    if (leaf<0 || phase<0 || !std::isfinite(ratio) || ratio<0. || ratio>=1.)
        throw std::invalid_argument("Invalid Hilbert threshold or multiscale ratio");
    if (!multiscale && (phase || ratio!=0.))
        throw std::invalid_argument("Prefix threshold and ratio are only for multiscale sorting");
    if (!multiscale) return {leaf ? leaf : 1,0,0.};
    Parameters selected{leaf ? leaf : default_leaf,phase ? phase : default_phase,
                        ratio ? ratio : default_ratio};
    int steps=0;
    while (count>=selected.phase) {
        const auto prefix=static_cast<Eigen::Index>(static_cast<double>(count)*selected.ratio);
        if (prefix>=count || ++steps>256)
            throw std::invalid_argument("Multiscale prefix recursion exceeds its budget");
        count=prefix;
    }
    return selected;
}

template<class Sort>
struct Nonempty_sort {
    Sort sort;
    template<class It>
    void operator()(It first,It last) const
    {
        // The CGAL n-dimensional functors dereference their first iterator
        // even when Multiscale_sort hands them an empty prefix.
        if (first!=last) sort(first,last);
    }
};

template<class Sort,class Entries>
void apply_configured(Entries& ids,const Sort& sort,bool multiscale,const Parameters& p)
{
    if (ids.size()<2) return;
    using Guard=Nonempty_sort<Sort>;
    using Diff=typename Entries::difference_type;
    boost::rand48 random;
    boost::random_number_generator<boost::rand48,Diff> generator(random);
    CGAL::cpp98::random_shuffle(ids.begin(),ids.end(),generator);
    if (multiscale)
        CGAL::Multiscale_sort<Guard>(Guard{sort},p.phase,p.ratio)(ids.begin(),ids.end());
    else sort(ids.begin(),ids.end());
}

void check_rows(Rows points,bool middle)
{
    if (!points.allFinite() || points.rows() > (std::numeric_limits<int>::max)())
        throw std::invalid_argument("Expected finite points in the int32 row range");
    if (middle && points.size() && points.cwiseAbs().maxCoeff() > (std::numeric_limits<double>::max)()/2.)
        throw std::invalid_argument("Coordinate magnitude overflows the middle-pivot policy");
}

template<class Entries,class To_id>
Eigen::VectorXi to_order(const Entries& ids, To_id get_id)
{
    Eigen::VectorXi result(ids.size());
    for (std::size_t i=0;i<ids.size();++i) result(i)=static_cast<int>(get_id(ids[i]));
    return result;
}

Eigen::VectorXi get_order_configured(Rows points,bool multiscale,bool middle,int leaf,int phase,double ratio)
{
    if (points.cols()!=2 && points.cols()!=3)
        throw std::invalid_argument("Expected Nx2 or Nx3 points");
    check_rows(points,middle);
    const auto p=points.cols()==2 ? parameters(points.rows(),multiscale,leaf,phase,ratio,4,16,.25)
                                  : parameters(points.rows(),multiscale,leaf,phase,ratio,8,64,.125);
    const auto apply_policy=[&](auto policy) {
        using Policy=decltype(policy);
        std::vector<std::size_t> ids(points.rows());
        std::iota(ids.begin(),ids.end(),std::size_t{0});
        if (points.cols()==2) {
            std::vector<K::Point_2> sites;
            sites.reserve(ids.size());
            for (Eigen::Index i=0;i<points.rows();++i) sites.emplace_back(points(i,0),points(i,1));
            using Traits=CGAL::Spatial_sort_traits_adapter_2<K,CGAL::Pointer_property_map<K::Point_2>::type>;
            const Traits traits(CGAL::make_property_map(sites));
            apply_configured(ids,CGAL::Hilbert_sort_2<Traits,Policy>(traits,p.leaf),multiscale,p);
        } else {
            std::vector<K::Point_3> sites;
            sites.reserve(ids.size());
            for (Eigen::Index i=0;i<points.rows();++i) sites.emplace_back(points(i,0),points(i,1),points(i,2));
            using Traits=CGAL::Spatial_sort_traits_adapter_3<K,CGAL::Pointer_property_map<K::Point_3>::type>;
            const Traits traits(CGAL::make_property_map(sites));
            apply_configured(ids,CGAL::Hilbert_sort_3<Traits,Policy>(traits,p.leaf),multiscale,p);
        }
        return to_order(ids,[](auto id) {return id;});
    };
    return middle ? apply_policy(CGAL::Hilbert_sort_middle_policy())
                  : apply_policy(CGAL::Hilbert_sort_median_policy());
}

Eigen::VectorXi get_order_nd(Rows points,bool multiscale,bool middle,int leaf,int phase,double ratio)
{
    if (points.cols()<1 || points.cols()>12 || points.rows()>1000000)
        throw std::invalid_argument("Expected 1..12 dimensions and at most 1000000 points");
    check_rows(points,middle);
    const auto p=parameters(points.rows(),multiscale,leaf,phase,ratio,10,500,.05);
    using KD=CGAL::Cartesian_d<double>;
    using Point=KD::Point_d;
    std::vector<std::size_t> ids(points.rows());
    std::iota(ids.begin(),ids.end(),std::size_t{0});
    if (ids.size()>1) {
        std::vector<Point> sites;
        sites.reserve(ids.size());
        const auto columns=points.cols();
        for (Eigen::Index i=0;i<points.rows();++i) {
            const auto* start=points.data()+i*points.outerStride();
            sites.emplace_back(static_cast<int>(columns),start,start+columns);
        }
        using Traits=CGAL::Spatial_sort_traits_adapter_d<KD,CGAL::Pointer_property_map<Point>::type>;
        const Traits traits(CGAL::make_property_map(sites));
        if (middle)
            apply_configured(ids,CGAL::Hilbert_sort_d<Traits,CGAL::Hilbert_sort_middle_policy>(traits,p.leaf),
                             multiscale,p);
        else
            apply_configured(ids,CGAL::Hilbert_sort_d<Traits,CGAL::Hilbert_sort_median_policy>(traits,p.leaf),
                             multiscale,p);
    }
    return to_order(ids,[](auto id) {return id;});
}

struct Sphere_site : K::Point_3 {
    std::size_t row;
    Sphere_site(double x,double y,double z,std::size_t i=0) : K::Point_3(x,y,z),row(i) {}
};

struct Sphere_traits : K {
    using Point_3=Sphere_site;
};

Eigen::VectorXi get_order_sphere(Rows points,const Eigen::Vector3d& origin,double radius_squared,
                                 bool multiscale,bool middle,int leaf,int phase,double ratio)
{
    if (points.cols()!=3 || points.rows()>1000000 || !origin.allFinite() ||
        origin.cwiseAbs().maxCoeff()>1.e150 || !std::isfinite(radius_squared) ||
        radius_squared<=0. || radius_squared>1.e300)
        throw std::invalid_argument("Expected 3D points, finite center and positive squared radius");
    check_rows(points,middle);
    const auto p=parameters(points.rows(),multiscale,leaf,phase,ratio,4,16,.25);
    const auto radius=std::sqrt(radius_squared);
    std::vector<Sphere_site> sites;
    sites.reserve(points.rows());
    for (Eigen::Index i=0;i<points.rows();++i) {
        const Eigen::Vector3d normalized=(points.row(i).transpose()-origin)/radius;
        if (!normalized.allFinite() || std::abs(normalized.stableNorm()-1.)>1.e-8)
            throw std::invalid_argument("A point is not on the specified sphere");
        sites.emplace_back(points(i,0),points(i,1),points(i,2),i);
    }
    const Sphere_site center(origin(0),origin(1),origin(2));
    if (middle)
        apply_configured(sites,CGAL::Hilbert_sort_on_sphere_3<Sphere_traits,CGAL::Hilbert_sort_middle_policy>(
                             Sphere_traits{},radius_squared,center,p.leaf),multiscale,p);
    else
        apply_configured(sites,CGAL::Hilbert_sort_on_sphere_3<Sphere_traits,CGAL::Hilbert_sort_median_policy>(
                             Sphere_traits{},radius_squared,center,p.leaf),multiscale,p);
    return to_order(sites,[](const Sphere_site& site) {return site.row;});
}
}

NB_MODULE(_spatial_sorting,m) {
    m.def("get_order",&get_order,nb::call_guard<nb::gil_scoped_release>());
    m.def("get_order_configured",&get_order_configured,nb::call_guard<nb::gil_scoped_release>());
    m.def("get_order_nd",&get_order_nd,nb::call_guard<nb::gil_scoped_release>());
    m.def("get_order_sphere",&get_order_sphere,nb::call_guard<nb::gil_scoped_release>());
}
