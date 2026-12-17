// 可复用的 CGAL 原生序贯 Fréchet 邻居树，原始曲线编号不重排。
#include "frechet_extended.h"
#include <CGAL/Frechet_distance/Neighbor_search.h>
#include <nanobind/stl/vector.h>
#include <memory>
#include <mutex>

namespace {
using namespace frechet_extended;
using Index=Eigen::VectorXi;

template<int D>
class Curve_index {
    using U=Curve_type<D>;
    using Curve=typename U::Curve;
    using Native=CGAL::Frechet_distance::Neighbor_search<Curve,typename U::T>;

    std::vector<Curve> curves_;
    std::vector<int> regular_ids_,point_ids_;
    std::unique_ptr<Native> native_;
    std::mutex query_mutex_;
    double max_extent_=0.;

public:
    explicit Curve_index(const std::vector<Matrix>& rows)
    {
        if (rows.empty() || rows.size()>100000)
            throw std::invalid_argument("Expected 1 to 100000 curves");
        std::size_t samples=0;
        curves_.reserve(rows.size());
        std::vector<Curve> native_curves;
        native_curves.reserve(rows.size());
        for (std::size_t i=0;i<rows.size();++i) {
            check(rows[i],D);
            if (std::size_t(rows[i].rows())>1000000u-samples)
                throw std::overflow_error("Fréchet index exceeds its sample count budget");
            samples+=rows[i].rows();
            max_extent_=(std::max)(max_extent_,rows[i].cwiseAbs().maxCoeff());
            curves_.push_back(U::convert(rows[i]));
            if (curves_.back().size()==1) {
                point_ids_.push_back(int(i));
            } else {
                regular_ids_.push_back(int(i));
                native_curves.push_back(curves_.back());
            }
        }
        if (!native_curves.empty())
            native_=std::make_unique<Native>(native_curves,CGAL::Sequential_tag{});
    }

    Index get_close_curves(const Matrix& p,double limit)
    {
        check(p,D);
        if (!std::isfinite(limit) || limit<0.)
            throw std::invalid_argument("Fréchet threshold must be finite and nonnegative");
        const double inf=std::numeric_limits<double>::infinity();
        const double upper=std::nextafter(D*std::nextafter(max_extent_+p.cwiseAbs().maxCoeff(),inf),inf);
        if (limit>=upper) {
            Index all(curves_.size());
            for (Eigen::Index i=0;i<all.size();++i) all(i)=int(i);
            return all;
        }
        const auto query=U::convert(p);
        std::vector<int> result;
        if (query.size()==1) {
            // 单点的连续距离是点到折线顶点最大距离；不用需有边的树接口。
            for (std::size_t i=0;i<curves_.size();++i)
                if (!U::too_far(curves_[i],query,limit)) result.push_back(int(i));
        } else {
            if (native_) {
                std::scoped_lock lock(query_mutex_);
                const auto indices=native_->template get_close_curves<CGAL::Sequential_tag>(query,limit);
                for (const auto id:indices) {
                    if (id>=regular_ids_.size()) throw std::runtime_error("CGAL returned invalid curve ID");
                    result.push_back(regular_ids_[id]);
                }
            }
            for (auto i:point_ids_)
                if (!U::too_far(curves_[i],query,limit)) result.push_back(i);
            std::sort(result.begin(),result.end());
            if (std::adjacent_find(result.begin(),result.end())!=result.end())
                throw std::runtime_error("CGAL returned the same curve ID more than once");
        }
        Index out(result.size());
        for (std::size_t i=0;i<result.size();++i) out(i)=result[i];
        return out;
    }
};

template<int D>
void bind_index(nb::module_& m,const char* name)
{
    using T=Curve_index<D>;
    nb::class_<T>(m,name)
        .def(nb::init<const std::vector<Matrix>&>(),"curves"_a,nb::call_guard<nb::gil_scoped_release>())
        .def("get_close_curves",&T::get_close_curves,"query"_a,"threshold"_a,
             nb::call_guard<nb::gil_scoped_release>());
}
}

NB_MODULE(_frechet_neighbors,m)
{
    bind_index<2>(m,"CurveIndex2");
    bind_index<3>(m,"CurveIndex3");
    bind_index<4>(m,"CurveIndex4");
}
