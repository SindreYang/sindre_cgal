// 二维线段包络：区间和端点事件分别保留，支持断点不连续。
#include "compas.h"
#include <CGAL/Arr_curve_data_traits_2.h>
#include <CGAL/Arr_segment_traits_2.h>
#include <CGAL/Cartesian.h>
#include <CGAL/Envelope_diagram_1.h>
#include <CGAL/Exact_rational.h>
#include <CGAL/envelope_2.h>
#include <array>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {
using K=CGAL::Cartesian<CGAL::Exact_rational>;
using Basic=CGAL::Arr_segment_traits_2<K>;
using Traits=CGAL::Arr_curve_data_traits_2<Basic,int>;
using Diagram=CGAL::Envelope_diagram_1<Traits>;
using P=K::Point_2;
using Rows=Eigen::Ref<const compas::RowMatrixXd>;
using Matrix=compas::RowMatrixXd;
using Indices=Eigen::VectorXi;

int index(std::size_t count)
{
    if (count>static_cast<std::size_t>((std::numeric_limits<int>::max)()))
        throw std::overflow_error("Envelope exceeds int32 array limits");
    return static_cast<int>(count);
}

double scalar(const K::FT& x)
{
    const double d=CGAL::to_double(x);
    if (!std::isfinite(d)) throw std::overflow_error("Envelope output exceeds float64 range");
    return d;
}

struct CSR {
    std::vector<int> ids;
    std::vector<int> offsets{0};
    template<class Feature> void append(Feature feature) {
        std::set<int> sources;
        for (auto it=feature->curves_begin();it!=feature->curves_end();++it)
            sources.insert(it->data());
        ids.insert(ids.end(), sources.begin(), sources.end());
        offsets.push_back(index(ids.size()));
    }
    static Indices array(const std::vector<int>& r) {
        Indices x(index(r.size()));
        for (std::size_t i=0;i<r.size();++i) x(i)=r[i];
        return x;
    }
};

auto envelope(Rows segments,bool lower)
{
    if (segments.cols()!=4 || !segments.allFinite() || segments.rows()>(std::numeric_limits<int>::max)())
        throw std::invalid_argument("Expected finite Nx4 segments with int32 row indices");
    std::vector<Traits::X_monotone_curve_2> curves;
    curves.reserve(segments.rows());
    for (Eigen::Index i=0;i<segments.rows();++i) {
        const P p(segments(i,0),segments(i,1)),q(segments(i,2),segments(i,3));
        if (p==q) throw std::invalid_argument("Envelope requires nonzero-length segments");
        curves.emplace_back(Basic::X_monotone_curve_2(p,q),static_cast<int>(i));
    }
    std::vector<std::array<double,4>> edges;
    std::vector<std::array<double,2>> vertices;
    CSR edge_ids, vertex_ids;
    if (!curves.empty()) {
        Diagram d;
        if (lower) CGAL::lower_envelope_x_monotone_2(curves.begin(),curves.end(),d);
        else CGAL::upper_envelope_x_monotone_2(curves.begin(),curves.end(),d);
        // 顶点表示精确 x 处的事件；相邻非空区间端部高度可能与它不同。
        for (auto e=d.leftmost();e!=d.rightmost();e=e->right()->right()) {
            const auto v=e->right();
            if (!v) throw std::runtime_error("Envelope diagram lacks a finite event");
            const auto& pm=v->point();
            const double x=scalar(pm.x());
            if (!vertices.empty() && !(x>vertices.back()[0]))
                throw std::runtime_error("Distinct envelope x events coalesce in float64");
            if (!e->is_empty()) {
                if (!e->left()) throw std::runtime_error("Expected a finite segment interval");
                const auto& left=e->left()->point();
                const auto& c=*e->curves_begin();
                const auto& a=c.source();
                const auto& b=c.target();
                if (a.x()==b.x()) throw std::runtime_error("Vertical source for an open interval");
                const auto height=[&](const K::FT& x0) -> K::FT {
                    return a.y()+(x0-a.x())*(b.y()-a.y())/(b.x()-a.x());
                };
                edges.push_back({scalar(left.x()),scalar(height(left.x())),x,scalar(height(pm.x()))});
                edge_ids.append(e);
            }
            vertices.push_back({x,scalar(pm.y())});
            vertex_ids.append(v);
        }
        if (!d.rightmost()->is_empty())
            throw std::runtime_error("A bounded segment produced an infinite interval");
    }
    Matrix em(index(edges.size()),4),vm(index(vertices.size()),2);
    for (std::size_t i=0;i<edges.size();++i) for (int j=0;j<4;++j) em(i,j)=edges[i][j];
    for (std::size_t i=0;i<vertices.size();++i) for (int j=0;j<2;++j) vm(i,j)=vertices[i][j];
    return std::make_tuple(std::move(em),std::move(vm),CSR::array(edge_ids.offsets),CSR::array(edge_ids.ids),
                           CSR::array(vertex_ids.offsets),CSR::array(vertex_ids.ids));
}
}
NB_MODULE(_segment_envelope,m) { m.def("envelope",&envelope,nb::call_guard<nb::gil_scoped_release>()); }
