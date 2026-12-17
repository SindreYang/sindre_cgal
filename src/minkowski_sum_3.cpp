// 有界闭壳体的三维精确 Minkowski 和。
#include "convex_decomposition_contract.h"
#include <nanobind/stl/pair.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Nef_3/SNC_indexed_items.h>
#include <CGAL/Nef_polyhedron_3.h>
#include <CGAL/boost/graph/convert_nef_polyhedron_to_polygon_mesh.h>
#include <CGAL/minkowski_sum_3.h>
#include <array>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
using K=CGAL::Exact_predicates_exact_constructions_kernel;
using Nef=CGAL::Nef_polyhedron_3<K,CGAL::SNC_indexed_items>;
using P=K::Point_3;
using ExactMesh=CGAL::Surface_mesh<P>;
using convex_decomposition::V;
using convex_decomposition::F;
using convex_decomposition::VRef;
using convex_decomposition::FRef;

int size(std::size_t n) {
    if (n>static_cast<std::size_t>((std::numeric_limits<int>::max)()))
        throw std::overflow_error("Minkowski mesh exceeds the int32 index range");
    return static_cast<int>(n);
}

Nef solid(VRef v,FRef f)
{
    size(v.rows());
    size(f.rows());
    convex_decomposition::check_input(v,f);
    ExactMesh surface;
    for (Eigen::Index i=0;i<v.rows();++i)
        surface.add_vertex(P(v(i,0),v(i,1),v(i,2)));
    const auto id=[](int i){ return ExactMesh::Vertex_index(i); };
    for (Eigen::Index i=0;i<f.rows();++i)
        if (surface.add_face(id(f(i,0)),id(f(i,1)),id(f(i,2)))==ExactMesh::null_face())
            throw std::invalid_argument("Exact Minkowski shell conversion rejected a face");
    auto n=Nef(surface);
    if (!n.is_valid() || !n.is_simple() || !n.is_bounded() || n.is_empty())
        throw std::invalid_argument("Expected a valid bounded Minkowski solid");
    return n;
}

std::pair<V,F> run(VRef av,FRef af,VRef bv,FRef bf)
{
    auto a=solid(av,af), b=solid(bv,bf);
    auto result=CGAL::minkowski_sum_3(a,b).regularization();
    if (result.is_empty() || !result.is_valid() || !result.is_simple() || !result.is_bounded())
        throw std::runtime_error("Minkowski result has no valid bounded manifold representation");
    if (result.number_of_volumes()!=2)
        throw std::runtime_error("Minkowski result cannot be represented as one bounded shell");
    std::vector<P> p;
    std::vector<std::vector<std::size_t>> tri;
    CGAL::convert_nef_polyhedron_to_polygon_soup(result,p,tri,true);
    if (p.size()<4 || tri.size()<4)
        throw std::runtime_error("Minkowski result has no closed triangle shell");
    V v(size(p.size()),3);
    F f(size(tri.size()),3);
    std::array<K::FT,3> lower{p[0].x(),p[0].y(),p[0].z()}, upper=lower;
    for (std::size_t i=0;i<p.size();++i) {
        const std::array<K::FT,3> pos{p[i].x(),p[i].y(),p[i].z()};
        for (int d=0;d<3;++d) {
            if (pos[d]<lower[d]) lower[d]=pos[d];
            if (pos[d]>upper[d]) upper[d]=pos[d];
            v(i,d)=CGAL::to_double(CGAL::exact(pos[d]));
        }
    }
    // Minkowski 和的每轴极值等于两个输入极值之和，检查精确输出未退化/遗失极点。
    for (int d=0;d<3;++d) {
        if (lower[d]!=K::FT(av.col(d).minCoeff())+K::FT(bv.col(d).minCoeff())
            || upper[d]!=K::FT(av.col(d).maxCoeff())+K::FT(bv.col(d).maxCoeff()))
            throw std::runtime_error("Minkowski shell does not preserve exact extrema");
    }
    for (std::size_t i=0;i<tri.size();++i) {
        if (tri[i].size()!=3)
            throw std::runtime_error("Minkowski shell did not triangulate a face");
        for (int j=0;j<3;++j) {
            if (tri[i][j]>=p.size()) throw std::runtime_error("Invalid Minkowski face index");
            f(i,j)=static_cast<int>(tri[i][j]);
        }
    }
    try {
        convex_decomposition::check_input(v,f);
    } catch(const std::invalid_argument& e) {
        throw std::runtime_error(std::string("Minkowski result is not representable as one float64 shell: ")+e.what());
    }
    return {std::move(v),std::move(f)};
}
}

void bind_bounded_nef_minkowski(nb::module_& m);
NB_MODULE(_minkowski_sum_3,m) {
    m.def("add",&run,nb::call_guard<nb::gil_scoped_release>());
    bind_bounded_nef_minkowski(m);
}
