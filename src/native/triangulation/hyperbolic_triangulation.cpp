// Poincaré 单位圆盘双曲 Delaunay，使用 CGAL 精确圆核，不依赖 CORE/LEDA。
#include "compas.h"
#include <CGAL/Exact_circular_kernel_2.h>
#include <CGAL/Hyperbolic_Delaunay_triangulation_2.h>
#include <CGAL/Hyperbolic_Delaunay_triangulation_CK_traits_2.h>
#include <algorithm>
#include <array>
#include <limits>
#include <map>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {
using Traits = CGAL::Hyperbolic_Delaunay_triangulation_CK_traits_2<CGAL::Exact_circular_kernel_2>;
using Triangulation = CGAL::Hyperbolic_Delaunay_triangulation_2<Traits>;
using Point = Triangulation::Point;
using Rows = Eigen::Ref<const compas::RowMatrixXd>;

auto triangulate(Rows points)
{
    if (points.cols()!=2 || !points.allFinite()
        || points.rows()>(std::numeric_limits<int>::max)())
        throw std::invalid_argument("Expected finite (N, 2) Poincare disk coordinates with int32 indices");
    auto less = [](const Point& a, const Point& b) { return CGAL::compare_xy(a,b)==CGAL::SMALLER; };
    std::map<Point,int,decltype(less)> origins(less);
    std::vector<Point> unique;
    unique.reserve(points.rows());
    Eigen::VectorXi representatives(points.rows());
    for (Eigen::Index i=0; i<points.rows(); ++i) {
        const Point p(points(i,0),points(i,1));
        if (p.x()*p.x()+p.y()*p.y()>=Traits::FT(1))
            throw std::invalid_argument("Poincare coordinates must lie strictly inside the unit disk");
        const auto [record,created] = origins.emplace(p,static_cast<int>(i));
        if (created) unique.push_back(p);
        representatives[i]=record->second;
    }

    Triangulation tr;
    tr.insert(unique.begin(),unique.end());
    if (tr.number_of_vertices()!=unique.size())
        throw std::runtime_error("CGAL did not preserve distinct disk points");
    auto id = [&](const Triangulation::Vertex_handle& v) {
        if (tr.is_infinite(v)) throw std::runtime_error("Unexpected infinite hyperbolic vertex");
        return origins.at(v->point());
    };

    // 保留 CGAL 绕序，仅循环移动起点；行序与 CGAL 的迭代顺序无关。
    std::vector<std::array<int,3>> faces;
    for (auto f=tr.hyperbolic_faces_begin(); f!=tr.hyperbolic_faces_end(); ++f) {
        std::array<int,3> abc{id(f->vertex(0)),id(f->vertex(1)),id(f->vertex(2))};
        std::rotate(abc.begin(),std::min_element(abc.begin(),abc.end()),abc.end());
        faces.push_back(abc);
    }
    std::sort(faces.begin(),faces.end());

    // 双曲边可能没有三角形邻面，不能由 faces 推导全部边。
    std::vector<std::array<int,2>> edges;
    for (auto it=tr.hyperbolic_edges_begin(); it!=tr.hyperbolic_edges_end(); ++it) {
        const auto& [f,i]=*it;
        std::array<int,2> ab{id(f->vertex((i+1)%3)),id(f->vertex((i+2)%3))};
        if (ab[1]<ab[0]) std::swap(ab[0],ab[1]);
        edges.push_back(ab);
    }
    std::sort(edges.begin(),edges.end());
    edges.erase(std::unique(edges.begin(),edges.end()),edges.end());
    compas::RowMatrixXi F(faces.size(),3), E(edges.size(),2);
    for (std::size_t i=0;i<faces.size();++i)
        F.row(i) << faces[i][0],faces[i][1],faces[i][2];
    for (std::size_t i=0;i<edges.size();++i)
        E.row(i) << edges[i][0],edges[i][1];
    return std::make_tuple(std::move(F),std::move(E),std::move(representatives));
}
}

NB_MODULE(_hyperbolic_triangulation,m)
{
    m.def("triangulate",&triangulate,"points"_a);
}
