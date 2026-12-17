#pragma once
// 区分外环、孔环与普通线约束，沿原始环的 CGAL 子约束标记实际三角面。
#include "triangulation.h"
#include <CGAL/Constrained_triangulation_plus_2.h>
#include <CGAL/box_intersection_d.h>
#include <CGAL/intersections.h>
#include <array>
#include <algorithm>
#include <deque>
#include <map>
#include <stdexcept>

namespace cdt_domain {
using Rows = Eigen::Ref<const compas::RowMatrixXd>;

template<class Tri>
std::vector<typename Tri::Point> coordinates(Rows rows)
{
    if (rows.cols()<2 || !rows.allFinite())
        throw std::invalid_argument("Expected finite vertices with at least two coordinates per row");
    std::vector<typename Tri::Point> out;
    out.reserve(rows.rows());
    for (Eigen::Index i=0; i<rows.rows(); ++i)
        out.emplace_back(rows(i,0), rows(i,1));
    return out;
}

template<class Tri>
std::vector<typename Tri::Point> curve_points(Rows rows)
{
    auto pts=coordinates<Tri>(rows);
    pts.erase(std::unique(pts.begin(), pts.end()), pts.end());
    return pts;
}

template<class Tri>
CGAL::Polygon_2<typename Tri::Geom_traits> ring_from_rows(Rows rows)
{
    auto p=curve_points<Tri>(rows);
    if (p.size()>=2 && p.front()==p.back())
        p.pop_back();
    if (p.size()<3)
        throw std::invalid_argument("A boundary or hole requires at least three distinct vertices");
    CGAL::Polygon_2<typename Tri::Geom_traits> ring(p.begin(),p.end());
    if (!ring.is_simple() || ring.orientation()==CGAL::COLLINEAR)
        throw std::invalid_argument("Boundary and holes must be simple nondegenerate rings");
    return ring;
}

template<class Polygon>
void validate_holes(const std::vector<Polygon>& rings)
{
    if (rings.size()==1) return;

    using Point=typename Polygon::Point_2;
    using Segment=typename Polygon::Segment_2;
    using Box=CGAL::Box_intersection_d::Box_with_info_d<double,2,std::size_t>;
    struct BoundaryEdge { Segment segment; std::size_t ring; };
    std::array<std::vector<double>,2> ranks;
    for (const auto& ring : rings) {
        for (const Point& p : ring) {
            ranks[0].push_back(CGAL::to_double(p.x()));
            ranks[1].push_back(CGAL::to_double(p.y()));
        }
    }
    for (auto& axis : ranks) {
        std::sort(axis.begin(),axis.end());
        axis.erase(std::unique(axis.begin(),axis.end()),axis.end());
    }
    const auto bbox=[&](const Point& p) {
        const std::array<double,2> xy={CGAL::to_double(p.x()),CGAL::to_double(p.y())};
        std::array<double,2> rank;
        for (int k=0; k<2; ++k)
            rank[k]=static_cast<double>(std::lower_bound(ranks[k].begin(),ranks[k].end(),xy[k])-ranks[k].begin());
        return CGAL::Bbox_2(rank[0],rank[1],rank[0],rank[1]);
    };
    // 输入坐标的有序秩作为宽阶段，避免大坐标和 CGAL 哨兵冲突。
    // 两条环边是否接触仍由该内核的精确相交谓词判定。
    std::vector<BoundaryEdge> edges;
    std::vector<Box> edge_boxes, hole_boxes;
    for (std::size_t i=0; i<rings.size(); ++i) {
        CGAL::Bbox_2 ring_box;
        for (const auto& e : rings[i].edges()) {
            const auto b=bbox(e.source())+bbox(e.target());
            ring_box=ring_box+b;
            edge_boxes.emplace_back(b,edges.size());
            edges.push_back({e,i});
        }
        if (i) hole_boxes.emplace_back(ring_box,i);
    }
    CGAL::box_self_intersection_d(edge_boxes.begin(),edge_boxes.end(),[&](const Box& a,const Box& b) {
        const auto& u=edges[a.info()];
        const auto& v=edges[b.info()];
        if (u.ring!=v.ring && CGAL::do_intersect(u.segment,v.segment))
            throw std::invalid_argument("Hole boundaries must not cross or touch the outer ring or other holes");
    });
    // 环边已确认不相交。一个代表点足以严格判定包含；这也排除了嵌套孔。
    for (std::size_t i=1; i<rings.size(); ++i)
        if (rings.front().bounded_side(rings[i][0])!=CGAL::ON_BOUNDED_SIDE)
            throw std::invalid_argument("Every hole must lie strictly inside the outer ring");
    if (hole_boxes.size()<2) return;
    CGAL::box_self_intersection_d(hole_boxes.begin(),hole_boxes.end(),[&](const Box& a,const Box& b) {
        const auto& u=rings[a.info()];
        const auto& v=rings[b.info()];
        if (u.bounded_side(v[0])!=CGAL::ON_UNBOUNDED_SIDE || v.bounded_side(u[0])!=CGAL::ON_UNBOUNDED_SIDE)
            throw std::invalid_argument("Holes must not overlap or contain other holes");
    });
}

template<class Tri>
typename Tri::Constraint_id add_ring(Tri& tr, const CGAL::Polygon_2<typename Tri::Geom_traits>& ring)
{
    const auto id=tr.insert_constraint(ring.vertices_begin(),ring.vertices_end(),true);
    if (id==nullptr)
        throw std::runtime_error("CGAL did not retain a boundary or hole constraint");
    return id;
}

template<class Vertex>
std::pair<Vertex,Vertex> edge_key(Vertex a, Vertex b)
{
    return a<b ? std::make_pair(a,b) : std::make_pair(b,a);
}

template<class Tri>
void mark_domain(Tri& tr, const std::vector<std::pair<typename Tri::Constraint_id,int>>& rings)
{
    using Vertex=typename Tri::Vertex_handle;
    using Face=typename Tri::Face_handle;
    // CGAL 保存原始环的拆分链，包括新交点和 conforming 插点。普通线
    // 与环重叠时只计环的角色；普通线即使围成闭环，也不会变成孔洞。
    std::map<std::pair<Vertex,Vertex>,int> barriers;
    for (const auto& [id,bit] : rings) {
        auto it=tr.vertices_in_constraint_begin(id);
        const auto end=tr.vertices_in_constraint_end(id);
        if (it==end)
            throw std::runtime_error("CGAL lost the boundary or hole constraint chain");
        Vertex v=*it++;
        for (; it!=end; ++it) {
            if (v!=*it)
                barriers[edge_key(v,*it)]^=bit;
            v=*it;
        }
    }

    for (Face f : tr.all_face_handles()) f->info()=-1;
    Face outside=tr.infinite_face();
    outside->info()=0;
    std::deque<Face> pending{outside};
    while (!pending.empty()) {
        Face f=pending.front();
        pending.pop_front();
        for (int i=0; i<3; ++i) {
            Face n=f->neighbor(i);
            int bits=f->info();
            if (tr.is_constrained(typename Tri::Edge(f,i))) {
                const auto it=barriers.find(edge_key(f->vertex(Tri::ccw(i)),f->vertex(Tri::cw(i))));
                if (it!=barriers.end()) bits^=it->second;
            }
            if (n->info()<0) {
                n->info()=bits;
                pending.push_back(n);
            } else if (n->info()!=bits) {
                throw std::runtime_error("Inconsistent closed constraint boundary");
            }
        }
    }
}

inline void require_distinct_rounded_face(const compas::RowMatrixXd& vertices, int a, int b, int c)
{
    using Point=compas::Kernel::Point_2;
    const auto xy=[&](int i) { return Point(vertices(i,0),vertices(i,1)); };
    // EPICK 这里仅作谓词：检查者处理的是输出中实际可见的二进制浮点坐标。
    if (CGAL::orientation(xy(a),xy(b),xy(c))!=CGAL::LEFT_TURN)
        throw std::overflow_error("The CDT face cannot remain nondegenerate and oriented in float64");
}

template<class Tri>
auto insert_constraints(Tri& tr, Rows boundary, Rows internal,
                        const std::vector<compas::RowMatrixXd>& holes,
                        const std::vector<compas::RowMatrixXd>& curves,
                        std::vector<typename Tri::Constraint_id>* ordered=nullptr)
{
    std::vector<CGAL::Polygon_2<typename Tri::Geom_traits>> polygons;
    polygons.reserve(1+holes.size());
    polygons.push_back(ring_from_rows<Tri>(boundary));
    for (const auto& rows : holes)
        polygons.push_back(ring_from_rows<Tri>(rows));
    validate_holes(polygons);
    const auto points=coordinates<Tri>(internal);
    tr.insert(points.begin(),points.end());
    std::vector<std::pair<typename Tri::Constraint_id,int>> rings;
    for (std::size_t i=0; i<polygons.size(); ++i) {
        const auto id=add_ring(tr,polygons[i]);
        rings.emplace_back(id,i==0?1:2);
        if (ordered) ordered->push_back(id);
    }
    for (const auto& rows : curves) {
        const auto p=curve_points<Tri>(rows);
        if (p.size()<2)
            throw std::invalid_argument("An internal constraint needs at least two distinct vertices");
        const auto id=tr.insert_constraint(p.begin(),p.end());
        if (id==nullptr)
            throw std::runtime_error("CGAL did not retain an internal constraint");
        if (ordered) ordered->push_back(id);
    }
    return rings;
}
}
