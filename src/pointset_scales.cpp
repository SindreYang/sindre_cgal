// CGAL 点集的全局近邻间距和局部采样尺度。
#include "compas.h"
#include <CGAL/compute_average_spacing.h>
#include <CGAL/estimate_scale.h>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {
using Matrix=compas::RowMatrixXd;
using Rows=Eigen::Ref<const Matrix>;
using K=compas::Kernel;

void check(Rows samples,int min_count)
{
    if ((samples.cols()!=2 && samples.cols()!=3) || samples.rows()<min_count
        || samples.rows()>(std::numeric_limits<int>::max)() || !samples.allFinite())
        throw std::invalid_argument("Expected finite Nx2 or Nx3 samples with enough rows");
}

double distance_scale(Rows centered)
{
    const double s=centered.cwiseAbs().maxCoeff();
    if (!std::isfinite(s) || s==0.)
        throw std::invalid_argument("Point set has no usable finite extent");
    return s;
}

template<class P>
std::vector<P> vectors(const Matrix& m)
{
    std::vector<P> p;
    p.reserve(m.rows());
    for (Eigen::Index i=0;i<m.rows();++i) {
        if constexpr (std::is_same_v<P,K::Point_2>) p.emplace_back(m(i,0),m(i,1));
        else p.emplace_back(m(i,0),m(i,1),m(i,2));
    }
    return p;
}

template<class P>
std::tuple<Eigen::VectorXi,Eigen::VectorXd>
estim(const Matrix& samples,const Matrix& query,double scale)
{
    auto p=vectors<P>(samples), q=vectors<P>(query);
    const std::set<P> unique(p.begin(),p.end());
    if (unique.size()!=p.size())
        throw std::invalid_argument("Local scales require distinct samples at float64 precision");
    std::vector<std::size_t> ks;
    std::vector<double> distances;
    CGAL::estimate_local_k_neighbor_scales(p,q,std::back_inserter(ks));
    CGAL::estimate_local_range_scales(p,q,std::back_inserter(distances));
    if (ks.size()!=q.size() || distances.size()!=q.size())
        throw std::runtime_error("Unexpected CGAL scale output length");
    Eigen::VectorXi k(q.size());
    Eigen::VectorXd r(q.size());
    for (std::size_t i=0;i<ks.size();++i) {
        // CGAL 局部范围结果为平方距离，换回原始坐标的线性长度。
        const double d=std::sqrt(distances[i])*scale;
        if (ks[i]<6 || ks[i]>static_cast<std::size_t>((std::numeric_limits<int>::max)())
            || !std::isfinite(d) || d<=0.)
            throw std::runtime_error("CGAL could not estimate a positive finite local scale");
        k(i)=static_cast<int>(ks[i]);
        r(i)=d;
    }
    return {std::move(k),std::move(r)};
}

auto get_local(Rows samples,Rows query)
{
    check(samples,6);
    if (query.cols()!=samples.cols() || !query.allFinite() ||
        query.rows()>(std::numeric_limits<int>::max)())
        throw std::invalid_argument("Expected finite queries in the sample dimension");
    const auto origin=samples.row(0).eval();
    Matrix p=samples.rowwise()-origin;
    const double scale=distance_scale(p);
    p/=scale;
    Matrix q=query.rowwise()-origin;
    q/=scale;
    if (!q.allFinite() || (q.size() && q.cwiseAbs().maxCoeff()>1e140))
        throw std::invalid_argument("Query extent is incompatible with sample scale");
    return samples.cols()==2 ? estim<K::Point_2>(p,q,scale) : estim<K::Point_3>(p,q,scale);
}

template<class P>
std::tuple<int,double> global_for(const Matrix& m,double scale)
{
    const auto points=vectors<P>(m);
    if (std::set<P>(points.begin(),points.end()).size()!=points.size())
        throw std::invalid_argument("Global scales require distinct samples at float64 precision");
    const auto k=CGAL::estimate_global_k_neighbor_scale(points);
    // 全局 API 已从平方距离开根号；只恢复用户坐标的尺度。
    const double r=CGAL::estimate_global_range_scale(points)*scale;
    if (k<6 || k>points.size() || !(r>0.) || !std::isfinite(r))
        throw std::runtime_error("CGAL could not estimate a positive finite global scale");
    return {static_cast<int>(k),r};
}

auto get_global(Rows samples)
{
    check(samples,6);
    Matrix p=samples.rowwise()-samples.row(0);
    const double scale=distance_scale(p);
    p/=scale;
    return samples.cols()==2?global_for<K::Point_2>(p,scale):global_for<K::Point_3>(p,scale);
}

double average_spacing(Rows samples,int neighbors)
{
    check(samples,3);
    if (neighbors<2 || neighbors>=samples.rows())
        throw std::invalid_argument("Expected 2 <= neighbors < sample count");
    Matrix p=samples.rowwise()-samples.row(0);
    if (p.isZero(0.)) return 0.;
    const double scale=distance_scale(p);
    p/=scale;
    // 2D 点嵌入 z=0，不改变欧氏距离。
    if (p.cols()==2) {
        p.conservativeResize(p.rows(),3);
        p.col(2).setZero();
    }
    const double out=CGAL::compute_average_spacing<CGAL::Sequential_tag>(
        vectors<K::Point_3>(p),static_cast<unsigned>(neighbors))*scale;
    if (!std::isfinite(out)) throw std::runtime_error("Mean spacing exceeds float64 range");
    return out;
}
}

NB_MODULE(_pointset_scales,m)
{
    m.def("local_scales",&get_local,nb::call_guard<nb::gil_scoped_release>());
    m.def("global_scales",&get_global,nb::call_guard<nb::gil_scoped_release>());
    m.def("average_spacing",&average_spacing,nb::call_guard<nb::gil_scoped_release>());
}
