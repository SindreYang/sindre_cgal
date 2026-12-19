// 不启用舍入网格的精确三角面切分；在写回双精度后复检。
#include "repair_soup.h"
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Polygon_mesh_processing/autorefinement.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <algorithm>

namespace {
namespace PMP=CGAL::Polygon_mesh_processing;
using K=CGAL::Exact_predicates_exact_constructions_kernel;
using D=compas::RowMatrixXd;
using I=compas::RowMatrixXi;

std::tuple<D,I> refine(Eigen::Ref<const D> v,Eigen::Ref<const I> f)
{
    auto [input,triangles]=sindre_repair::read_soup(v,f);
    if (triangles.empty()) return {D(v),I(f)};
    std::vector<K::Point_3> points;
    points.reserve(input.size());
    for (const auto& p:input) points.emplace_back(p.x(),p.y(),p.z());
    const auto initial=points;
    const auto ok=PMP::autorefine_triangle_soup(
        points,triangles,CGAL::parameters::apply_iterative_snap_rounding(false));
    const auto limit=static_cast<std::size_t>((std::numeric_limits<int>::max)());
    if (!ok || triangles.empty() || triangles.size()>limit || points.size()>limit ||
        points.size()<initial.size() || !std::equal(initial.begin(),initial.end(),points.begin()))
        throw std::runtime_error("Raw autorefinement could not preserve the input vertices");
    D out_v(points.size(),3);
    I out_f(triangles.size(),3);
    std::vector<compas::Point> verification;
    verification.reserve(points.size());
    for (std::size_t i=0;i<points.size();++i) {
        const auto& p=points[i];
        if (i<input.size()) out_v.row(i)=v.row(i);
        else out_v.row(i)<<CGAL::to_double(p.x()),CGAL::to_double(p.y()),CGAL::to_double(p.z());
        if (!out_v.row(i).allFinite()) throw std::runtime_error("Raw autorefinement cannot be exported as float64");
        verification.emplace_back(out_v(i,0),out_v(i,1),out_v(i,2));
    }
    for (std::size_t i=0;i<triangles.size();++i) {
        if (triangles[i].size()!=3 ||
            std::any_of(triangles[i].begin(),triangles[i].end(),[&](auto j){return j>=points.size();}))
            throw std::runtime_error("Raw autorefinement produced an invalid triangle");
        for (int j=0;j<3;++j) out_f(i,j)=static_cast<int>(triangles[i][j]);
    }
    if (PMP::does_triangle_soup_self_intersect(verification,triangles))
        throw std::runtime_error("Raw autorefinement reintroduced intersections after float64 conversion");
    return {std::move(out_v),std::move(out_f)};
}
} // namespace

NB_MODULE(_mesh_autorefine_raw,m)
{
    m.def("refine",&refine);
}
