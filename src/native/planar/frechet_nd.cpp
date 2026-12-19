// 固定维 Epeck_d 上的连续 Fréchet 原生谓词与有界区间。
#include "frechet_extended.h"
#include <nanobind/stl/pair.h>

namespace {
using namespace frechet_extended;

double check_pair(const Matrix& a,const Matrix& b,double threshold)
{
    const int dimension=int(a.cols());
    if (dimension<4 || dimension>6 || !std::isfinite(threshold) || threshold<0.)
        throw std::invalid_argument("Use 4 to 6 coordinates and a finite nonnegative threshold");
    check(a,dimension);
    check(b,dimension);
    const double inf=std::numeric_limits<double>::infinity();
    double bound=0.;
    for (int i=0;i<dimension;++i) {
        const double lo=(std::min)(a.col(i).minCoeff(),b.col(i).minCoeff());
        const double hi=(std::max)(a.col(i).maxCoeff(),b.col(i).maxCoeff());
        if (lo!=hi)
            bound=std::nextafter(bound+std::nextafter(hi-lo,inf),inf);
    }
    return bound;
}

template<int D>
bool exceeds_at(const Matrix& a,const Matrix& b,double distance)
{
    using T=Curve_type<D>;
    return T::too_far(T::convert(a),T::convert(b),distance);
}

bool exceeds(const Matrix& a,const Matrix& b,double parameter)
{
    if (parameter>=check_pair(a,b,parameter)) return false;
    if (a.cols()==4) return exceeds_at<4>(a,b,parameter);
    if (a.cols()==5) return exceeds_at<5>(a,b,parameter);
    return exceeds_at<6>(a,b,parameter);
}

template<int D>
std::pair<double,double> interval_at(const Matrix& a,const Matrix& b,double error,double span)
{
    using T=Curve_type<D>;
    return T::interval(T::convert(a),T::convert(b),error,span);
}

std::pair<double,double> interval(const Matrix& a,const Matrix& b,double error)
{
    const double span=check_pair(a,b,error);
    if (!(error>0.)) throw std::invalid_argument("Expected a strictly positive error bound");
    if (span==0.) return {0.,0.};
    if (error>=span) return {0.,span};
    if (span<1e-140 || error<64*std::numeric_limits<double>::epsilon()*span)
        throw std::invalid_argument("Rescale curves or increase the required error bound");
    if (a.cols()==4) return interval_at<4>(a,b,error,span);
    if (a.cols()==5) return interval_at<5>(a,b,error,span);
    return interval_at<6>(a,b,error,span);
}
}

NB_MODULE(_frechet_nd,m)
{
    m.def("exceeds",&exceeds,nb::call_guard<nb::gil_scoped_release>());
    m.def("interval",&interval,nb::call_guard<nb::gil_scoped_release>());
}
