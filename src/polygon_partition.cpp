// 用原生单调/凸分区切分简单多边形，仅返回原始顶点行号。
#include "planar_polygons.h"
#include <CGAL/Partition_traits_2.h>
#include <CGAL/Constrained_Delaunay_triangulation_2.h>
#include <CGAL/Constrained_triangulation_plus_2.h>
#include <CGAL/is_y_monotone_2.h>
#include <CGAL/partition_2.h>
#include <CGAL/partition_is_valid_2.h>
#include <nanobind/stl/vector.h>
#include <limits>
#include <array>
#include <cstdint>
#include <deque>
#include <list>
#include <map>
#include <set>

namespace {
using namespace planar;
using Traits = CGAL::Partition_traits_2<Kernel>;
using P = Kernel::Point_2;
using Poly = Traits::Polygon_2;

// 读取现有闭环约定，再用 CGAL 精确谓词判断纵向单调性。
bool is_y_monotone(const Matrix& rows)
{
    auto ring = read_ring(rows);
    if (!ring.is_simple() || ring.orientation() == CGAL::COLLINEAR)
        throw std::invalid_argument("Expected a simple ring with nonzero area");
    if (ring.is_clockwise_oriented()) ring.reverse_orientation();
    return CGAL::is_y_monotone_2(ring.vertices_begin(), ring.vertices_end(), Traits{});
}

std::vector<Eigen::VectorXi> partition(const Matrix& rows, int method)
{
    if (rows.rows() > std::numeric_limits<int>::max())
        throw std::invalid_argument("Polygon index exceeds int32 capacity");
    auto ring = read_ring(rows);
    if (!ring.is_simple() || ring.orientation() == CGAL::COLLINEAR)
        throw std::invalid_argument("Expected a simple ring with nonzero area");
    if (ring.is_clockwise_oriented()) ring.reverse_orientation();

    std::map<P,int,Kernel::Less_xy_2> index;
    for (Eigen::Index i = 0; i < rows.rows(); ++i)
        index.emplace(P(rows(i,0), rows(i,1)), static_cast<int>(i));

    std::list<Poly> parts;
    const auto a = ring.vertices_begin(), b = ring.vertices_end();
    if (method == 0) CGAL::y_monotone_partition_2(a,b,std::back_inserter(parts),Traits{});
    else if (method == 1) CGAL::approx_convex_partition_2(a,b,std::back_inserter(parts),Traits{});
    else if (method == 2) CGAL::greene_approx_convex_partition_2(a,b,std::back_inserter(parts),Traits{});
    else if (method == 3) CGAL::optimal_convex_partition_2(a,b,std::back_inserter(parts),Traits{});
    else throw std::invalid_argument("Unknown polygon partition method");

    if (!CGAL::partition_is_valid_2(a,b,parts.begin(),parts.end()))
        throw std::runtime_error("CGAL returned an invalid polygon partition");
    std::vector<Eigen::VectorXi> result;
    for (const auto& part : parts) {
        Eigen::VectorXi ids(part.size());
        Eigen::Index i = 0;
        for (const auto& point : part) ids(i++) = index.at(point);
        result.push_back(std::move(ids));
    }
    return result;
}
// 共享精确 CDT 统一外边界、中间 Steiner 点和不一致的共边细分。
// 有向边两侧传播原域和所有分片的覆盖数，避免对无效输入调用原生遍历。
bool check_partition(const Matrix& boundary,const std::vector<Matrix>& pieces,int mode)
{
    auto source=read_ring(boundary);
    if (!source.is_simple() || source.orientation()==CGAL::COLLINEAR)
        throw std::invalid_argument("Expected a simple ring with nonzero area");
    if (source.is_clockwise_oriented()) source.reverse_orientation();
    if (mode<0 || mode>2) throw std::invalid_argument("Unknown polygon partition validation mode");
    if (pieces.empty()) return false;
    if (pieces.size()>=(std::numeric_limits<int>::max)())
        throw std::overflow_error("Too many polygon partition pieces");

    using Cdt=CGAL::Constrained_Delaunay_triangulation_2<Kernel,CGAL::Default,CGAL::Exact_intersections_tag>;
    using Chart=CGAL::Constrained_triangulation_plus_2<Cdt>;
    using Vtx=Chart::Vertex_handle;
    using Face=Chart::Face_handle;
    using Edge=std::pair<Vtx,Vtx>;
    using Counts=std::array<std::int64_t,2>;
    Chart chart;
    std::vector<Chart::Constraint_id> ids;
    ids.reserve(pieces.size()+1);
    ids.push_back(chart.insert_constraint(source.vertices_begin(),source.vertices_end(),true));
    for (const auto& coords:pieces) {
        auto part=read_ring(coords);
        if (!part.is_simple() || part.orientation()==CGAL::COLLINEAR) return false;
        if (part.is_clockwise_oriented()) part.reverse_orientation();
        ids.push_back(chart.insert_constraint(part.vertices_begin(),part.vertices_end(),true));
    }

    const auto lt=std::less<Vtx>();
    std::map<Edge,Counts> transitions;
    std::vector<std::vector<P>> rings(ids.size());
    for (std::size_t index=0;index<ids.size();++index) {
        const auto loop=chart.vertices_in_constraint(ids[index]);
        if (loop.size()<4) throw std::runtime_error("Native partition topology lost a closed ring");
        auto current=loop.begin();
        const Vtx first=*current;
        auto previous=first;
        rings[index].push_back(first->point());
        for (++current;current!=loop.end();++current) {
            const Vtx next=*current;
            const bool forward=lt(previous,next);
            auto& weights=transitions[forward ? Edge(previous,next) : Edge(next,previous)];
            weights[index==0 ? 0 : 1]+=forward ? 1 : -1;
            previous=next;
            if (next!=first) rings[index].push_back(next->point());
        }
        if (previous!=first) throw std::runtime_error("Native partition boundary did not close");
    }
    std::map<Face,Counts> covers;
    std::deque<Face> todo;
    covers.emplace(chart.infinite_face(),Counts{0,0});
    todo.push_back(chart.infinite_face());
    while (!todo.empty()) {
        const auto f=todo.front();
        todo.pop_front();
        const auto coverage=covers.at(f);
        if ((coverage[0]!=0 && coverage[0]!=1) || coverage[1]!=coverage[0]) return false;
        for (int i=0;i<3;++i) {
            const auto a=f->vertex(chart.ccw(i)),b=f->vertex(chart.cw(i));
            const auto g=f->neighbor(i);
            auto next=coverage;
            if (!chart.is_infinite(a) && !chart.is_infinite(b)) {
                const bool forward=lt(a,b);
                const auto transfer=transitions.find(forward ? Edge(a,b) : Edge(b,a));
                // 当前面在有向边的左边，相邻面在右边。
                if (transfer!=transitions.end()) for (int r=0;r<2;++r)
                    next[r]-=(forward ? 1 : -1)*transfer->second[r];
            }
            const auto [at,added]=covers.emplace(g,next);
            if (added) todo.push_back(g);
            else if (at->second!=next) return false;
        }
    }

    // 原生边界遍历至少需要一个度二起点。加入同一条实际边上的精确
    // 中点，仅用于校验；不会改变区域、凸性和 y 单调性。
    const auto a=rings[0][0],b=rings[0][1];
    const auto mid=CGAL::midpoint(a,b);
    for (auto& ring:rings) for (std::size_t i=0;i<ring.size();++i) {
        const auto& p=ring[i];
        const auto& q=ring[(i+1)%ring.size()];
        if ((p==a && q==b) || (p==b && q==a)) {
            ring.insert(ring.begin()+static_cast<std::ptrdiff_t>(i+1),mid);
            break;
        }
    }
    std::list<Poly> native;
    for (std::size_t i=1;i<rings.size();++i)
        native.emplace_back(rings[i].begin(),rings[i].end());
    const auto first=rings[0].begin(),last=rings[0].end();
    if (mode==1) return CGAL::convex_partition_is_valid_2(first,last,native.begin(),native.end(),Traits{});
    if (mode==2) return CGAL::y_monotone_partition_is_valid_2(first,last,native.begin(),native.end(),Traits{});
    return CGAL::partition_is_valid_2(first,last,native.begin(),native.end(),Traits{});
}

}

NB_MODULE(_polygon_partition, m)
{
    m.def("is_y_monotone", &is_y_monotone, "ring"_a, nb::call_guard<nb::gil_scoped_release>());
    m.def("partition", &partition, "ring"_a, "method"_a, nb::call_guard<nb::gil_scoped_release>());
    m.def("check_partition",[](const Matrix& ring,const nb::iterable& rows,int mode) {
        std::vector<Matrix> pieces;
        for (auto item:rows) pieces.push_back(nb::cast<Matrix>(item));
        nb::gil_scoped_release unlocked;
        return check_partition(ring,pieces,mode);
    },"ring"_a,"pieces"_a,"mode"_a);
}
