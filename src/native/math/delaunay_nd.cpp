// CGAL 动态维欧氏 Delaunay：原输入行号、边界和单元邻接。
#include "compas.h"
#include <CGAL/Epick_d.h>
#include <CGAL/Delaunay_triangulation.h>
#include <array>
#include <limits>
#include <map>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {
using K=CGAL::Epick_d<CGAL::Dynamic_dimension_tag>;
using DT=CGAL::Delaunay_triangulation<K>;
using I=compas::RowMatrixXi;
using Rows=Eigen::Ref<const compas::RowMatrixXd>;

auto tetrahedralize(Rows points)
{
    const auto d=static_cast<int>(points.cols());
    const auto limit=(std::numeric_limits<int>::max)();
    if (d<4 || d>8 || points.rows()<d+1 || points.rows()>limit || !points.allFinite())
        throw std::invalid_argument("Expected finite NxD points with 4 <= D <= 8 and N >= D+1");
    DT triangulation(d);
    DT::Vertex_handle hint;
    std::map<DT::Vertex_handle,int> ids;
    Eigen::VectorXi representatives(points.rows());
    for (Eigen::Index i=0;i<points.rows();++i) {
        const auto* coords=points.row(i).data();
        const DT::Point p(coords,coords+d);
        hint = hint==DT::Vertex_handle() ? triangulation.insert(p) : triangulation.insert(p,hint);
        const auto [it,created]=ids.emplace(hint,static_cast<int>(i));
        representatives(i)=it->second;
    }
    if (triangulation.current_dimension()!=d)
        throw std::invalid_argument("Point cloud is not full dimensional");
    std::map<DT::Full_cell_handle,int> cell_ids;
    std::vector<DT::Full_cell_handle> cells;
    for (auto it=triangulation.full_cells_begin();it!=triangulation.full_cells_end();++it) {
        if (triangulation.is_infinite(it)) continue;
        if (cells.size()>=static_cast<std::size_t>(limit))
            throw std::overflow_error("Delaunay cell count exceeds int32 capacity");
        const DT::Full_cell_handle h=it;
        cell_ids.emplace(h,static_cast<int>(cells.size()));
        cells.push_back(h);
    }
    I simplices(cells.size(),d+1), adjacency(cells.size(),d+1);
    std::vector<std::vector<int>> hull;
    std::vector<DT::Point> verts;
    verts.reserve(d+1);
    const auto orientation=triangulation.geom_traits().orientation_d_object();
    for (std::size_t i=0;i<cells.size();++i) {
        const auto cell=cells[i];
        std::array<int,9> local{};
        for (int j=0;j<=d;++j) local[j]=j;
        verts.clear();
        for (int j=0;j<=d;++j) verts.push_back(cell->vertex(j)->point());
        const auto s=orientation(verts.begin(),verts.end());
        if (s==CGAL::ZERO) throw std::runtime_error("Degenerate Delaunay cell");
        if (s==CGAL::NEGATIVE) std::swap(local[0],local[1]);
        for (int j=0;j<=d;++j) {
            simplices(i,j)=ids.at(cell->vertex(local[j]));
            const auto other=cell->neighbor(local[j]);
            adjacency(i,j)=triangulation.is_infinite(other) ? -1 : cell_ids.at(other);
        }
        for (int j=0;j<=d;++j) {
            if (adjacency(i,j)!=-1) continue;
            std::vector<int> facet;
            facet.reserve(d);
            for (int k=0;k<=d;++k) if(k!=j) facet.push_back(simplices(i,k));
            // 正向单元的边界关联方向为 (-1)^j。
            if (j%2) std::swap(facet[0],facet[1]);
            hull.push_back(std::move(facet));
        }
    }
    I facets(hull.size(),d);
    for (std::size_t i=0;i<hull.size();++i)
        for (int j=0;j<d;++j) facets(i,j)=hull[i][j];
    return std::make_tuple(std::move(simplices),std::move(adjacency),std::move(facets),std::move(representatives));
}
}

NB_MODULE(_delaunay_nd,m) {
    m.def("triangulate",&tetrahedralize,nb::call_guard<nb::gil_scoped_release>());
}
