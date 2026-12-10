// 定向双曲属二 Bolza 曲面上的周期 Delaunay；仅此目标启用 CGAL 附带的 CORE。
#include "compas.h"
#include <CGAL/Periodic_4_hyperbolic_Delaunay_triangulation_2.h>
#include <CGAL/Periodic_4_hyperbolic_Delaunay_triangulation_traits_2.h>
#include <array>
#include <cmath>
#include <map>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {
using Traits = CGAL::Periodic_4_hyperbolic_Delaunay_triangulation_traits_2<>;
using Tri = CGAL::Periodic_4_hyperbolic_Delaunay_triangulation_2<Traits>;
using Point = Tri::Point;
using Rows = Eigen::Ref<const compas::RowMatrixXd>;

auto triangulate(Rows points)
{
    if (points.cols()!=2 || !points.allFinite() || points.rows()>4096)
        throw std::invalid_argument("Expected up to 4096 finite (x,y) rows");
    Traits traits;
    auto inside = traits.side_of_original_octagon_object();
    const auto lift = traits.construct_hyperbolic_point_2_object();
    const auto compare = [](const Point& a, const Point& b) {return CGAL::compare_xy(a,b)==CGAL::SMALLER;};
    std::map<Point,int,decltype(compare)> point_ids(compare);
    std::vector<Point> unique;
    std::vector<int> first_source;
    Eigen::VectorXi input_vertex(points.rows());

    for (int i=0; i<points.rows(); ++i) {
        const Point p(points(i,0),points(i,1));
        if (p.x()*p.x()+p.y()*p.y()>=Traits::FT(1) || inside(p)!=CGAL::ON_BOUNDED_SIDE)
            throw std::invalid_argument("Each point must be strictly inside the Bolza fundamental octagon");
        const auto [it,inserted] = point_ids.emplace(p,static_cast<int>(unique.size()));
        if (inserted) {
            unique.push_back(p);
            first_source.push_back(i);
        }
        input_vertex(i)=it->second;
    }

    Tri tr(traits);
    // 批量接口按顶点数增量计数，不能识别与用户点重合而变成真实点的辅助顶点。
    Tri::Face_handle hint;
    for (const auto& p : unique) {
        const auto v=tr.insert(p,hint);
        if (v==Tri::Vertex_handle() || v->point()!=p)
            throw std::runtime_error("CGAL did not insert a distinct interior site");
        hint=v->face();
    }
    tr.try_to_remove_dummy_vertices();
    if (!tr.is_valid() || tr.number_of_vertices()+2+tr.number_of_faces()!=tr.number_of_edges()
        || 3*tr.number_of_faces()!=2*tr.number_of_edges())
        throw std::runtime_error("CGAL produced invalid closed genus-2 periodic topology");

    const int nv=static_cast<int>(tr.number_of_vertices()), nf=static_cast<int>(tr.number_of_faces());
    compas::RowMatrixXd vertices(nv,2), lifted(nf,6);
    Eigen::VectorXi vertex_source=Eigen::VectorXi::Constant(nv,-1);
    compas::RowMatrixXi faces(nf,3), adjacent(nf,3), adjacent_sides(nf,3);
    std::map<Tri::Vertex_handle,int> vertex_ids;
    std::map<Tri::Face_handle,int> face_ids;
    int next_dummy=static_cast<int>(unique.size());

    const auto output_point = [](compas::RowMatrixXd& matrix, int row, int col, const Point& p) {
        const double x=CGAL::to_double(p.x()), y=CGAL::to_double(p.y());
        if (!std::isfinite(x) || !std::isfinite(y))
            throw std::runtime_error("Periodic chart coordinates are not finite");
        matrix(row,col)=x;
        matrix(row,col+1)=y;
    };

    for (auto v=tr.vertices_begin(); v!=tr.vertices_end(); ++v) {
        const auto known=point_ids.find(v->point());
        const int id=known==point_ids.end()?next_dummy++:known->second;
        if (id<0 || id>=nv || !vertex_ids.emplace(v,id).second)
            throw std::runtime_error("Unexpected CGAL vertex indexing");
        if (known!=point_ids.end()) {
            vertex_source(id)=first_source.at(static_cast<std::size_t>(id));
            vertices.row(id)=points.row(vertex_source(id));
        } else {
            output_point(vertices,id,0,v->point());
        }
    }
    if (next_dummy!=nv || nv-static_cast<int>(unique.size())!=tr.number_of_dummy_points()
        || (vertex_source.head(static_cast<int>(unique.size())).array()<0).any())
        throw std::runtime_error("CGAL vertex and dummy provenance do not match");

    int i=0;
    for (auto f=tr.faces_begin(); f!=tr.faces_end(); ++f) face_ids.emplace(f,i++);
    for (auto f=tr.faces_begin(); f!=tr.faces_end(); ++f) {
        const int fi=face_ids.at(f);
        for (int c=0; c<3; ++c) {
            faces(fi,c)=vertex_ids.at(f->vertex(c));
            const auto neighbor=f->neighbor(c);
            const int mirror=tr.mirror_index(f,c);
            if (mirror<0 || mirror>=3 || neighbor->neighbor(mirror)!=f
                || f->vertex((c+1)%3)!=neighbor->vertex((mirror+2)%3)
                || f->vertex((c+2)%3)!=neighbor->vertex((mirror+1)%3))
                throw std::runtime_error("CGAL face-to-face pairing does not close");
            adjacent(fi,c)=face_ids.at(neighbor);
            adjacent_sides(fi,c)=mirror;
            output_point(lifted,fi,2*c,lift(f->vertex(c)->point(),f->translation(c)));
        }
    }
    return std::make_tuple(vertices,vertex_source,input_vertex,faces,adjacent,adjacent_sides,lifted);
}
}

NB_MODULE(_bolza_triangulation, m)
{
    m.def("triangulate",&triangulate,"points"_a);
}
