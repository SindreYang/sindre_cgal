// CGAL 约束三角剖分上的二维折线联合简化。
#include "compas.h"

#include <CGAL/Constrained_Delaunay_triangulation_2.h>
#include <CGAL/Constrained_triangulation_plus_2.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Polyline_simplification_2/Squared_distance_cost.h>
#include <CGAL/Polyline_simplification_2/Scaled_squared_distance_cost.h>
#include <CGAL/Polyline_simplification_2/Hybrid_squared_distance_cost.h>
#include <CGAL/Polyline_simplification_2/Stop_below_count_ratio_threshold.h>
#include <CGAL/Polyline_simplification_2/Vertex_base_2.h>
#include <CGAL/Polyline_simplification_2/Stop_below_count_threshold.h>
#include <CGAL/Polyline_simplification_2/simplify.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <vector>

void validate_planar_simplification_region(const compas::RowMatrixXd& points, const Eigen::VectorXi& offsets);

namespace {
namespace PS = CGAL::Polyline_simplification_2;
using Kernel = CGAL::Exact_predicates_exact_constructions_kernel;
using Point = Kernel::Point_2;
using Vertex = PS::Vertex_base_2<Kernel>;
using Face = CGAL::Constrained_triangulation_face_base_2<Kernel>;
using Tds = CGAL::Triangulation_data_structure_2<Vertex, Face>;
using Cdt = CGAL::Constrained_Delaunay_triangulation_2<Kernel, Tds, CGAL::Exact_intersections_tag>;
using Network = CGAL::Constrained_triangulation_plus_2<Cdt>;
using Matrix = compas::RowMatrixXd;
using Rows = Eigen::Ref<const Matrix>;
using Ints = Eigen::Ref<const Eigen::VectorXi>;

// 若交点必须舍入，拒绝转换后新增的交会或线段坍缩。
void verify_rounded_network(const std::vector<Point>& points, Ints offsets, Ints closed, std::size_t distinct)
{
    Network rounded;
    std::vector<Network::Constraint_id> ids;
    for (Eigen::Index i = 0; i < closed.size(); ++i) {
        ids.push_back(rounded.insert_constraint(points.begin() + offsets[i], points.begin() + offsets[i + 1], closed[i] != 0));
    }
    if (rounded.number_of_vertices() != distinct) {
        throw std::runtime_error("Rounding changed planar polyline topology");
    }
    for (Eigen::Index i = 0; i < closed.size(); ++i) {
        if (rounded.vertices_in_constraint(ids[i]).size() != static_cast<std::size_t>(offsets[i + 1] - offsets[i] + closed[i])) {
            throw std::runtime_error("Rounding changed planar polyline junctions");
        }
    }
}

// 一组约束保持在同一原生 CDT，连续调用可复用点、邻接和折线历史。
class Simplifier {
    Network network_;
    std::vector<Network::Constraint_id> ids_;
    Eigen::VectorXi closed_;
    bool auxiliary_=false;
    bool valid_=true;
    bool holed_=false;

    void check() const
    {
        if (!valid_) throw std::runtime_error("Polyline constraint state is no longer valid");
    }

public:
    Simplifier(Rows points,Ints offsets,Ints closed,Ints protected_ids,bool holed)
        : closed_(closed),holed_(holed)
    {
        auto& network=network_;
        auto& ids=ids_;
        if (points.cols() != 2 || !points.allFinite() ||
            points.rows()>=(std::numeric_limits<int>::max)() ||
            offsets.size() != closed.size() + 1 || offsets[0] != 0 || offsets[offsets.size() - 1] != points.rows()) {
            throw std::invalid_argument("Expected finite Nx2 points and consistent polyline offsets");
        }
        for (Eigen::Index i = 0; i < closed.size(); ++i) {
            const int a = offsets[i], b = offsets[i + 1];
            if (a < 0 || b > points.rows() || b <= a || (closed[i] != 0 && closed[i] != 1)) {
                throw std::invalid_argument("Invalid planar polyline offsets or flags");
            }
            const bool loop = closed[i] != 0;
            if (b - a < (loop ? 3 : 2)) {
                throw std::invalid_argument("A closed polyline needs three vertices, and an open polyline needs two");
            }
            std::vector<Point> line;
            for (int j = a; j < b; ++j) {
                const Point p(points(j, 0), points(j, 1));
                if (!line.empty() && p == line.back()) {
                    throw std::invalid_argument("Adjacent polyline vertices must be distinct");
                }
                line.push_back(p);
            }
            if (line.front() == line.back()) {
                throw std::invalid_argument("Polyline endpoints must be distinct; use closed=True without a repeated endpoint");
            }
            if (loop && std::set<Point>(line.begin(), line.end()).size() < 3) {
                throw std::invalid_argument("A closed polyline needs three distinct vertices");
            }
            if (loop && std::all_of(line.begin() + 2, line.end(), [&](const Point& p) {
                    return CGAL::collinear(line[0], line[1], p);
                })) {
                throw std::invalid_argument("Closed polyline vertices must not be collinear");
            }
            ids.push_back(network.insert_constraint(line.begin(), line.end(), loop));
        }


        if (holed_) {
            if (closed.size()==0 || (closed.array()!=1).any())
                throw std::invalid_argument("A polygon with holes requires closed rings");
            validate_planar_simplification_region(points,offsets);
        }
        std::set<Point> fixed;
        for (int id:protected_ids) {
            if (id<0 || id>=points.rows()) throw std::invalid_argument("Invalid protected vertex index");
            fixed.emplace(points(id,0),points(id,1));
        }
        for (auto v=network.finite_vertices_begin();v!=network.finite_vertices_end();++v)
            if (fixed.contains(v->point())) v->set_removable(false);

        auxiliary_=network.dimension()==1;
        if (auxiliary_) {
            // 复用原生二维邻域保护；这个支撑点不代表输入几何。
            auto v=network.finite_vertices_begin();
            const Point p=v->point(),q=(++v)->point();
            network.insert(Point(p.x()-(q.y()-p.y()),p.y()+q.x()-p.x()))->set_removable(false);
        }
    }

    std::size_t run(double tolerance,int count,double ratio,int selected,int kind,double width,bool keep_history)
    {
        check();
        if (!std::isfinite(tolerance) || tolerance<0 || count<0 || !std::isfinite(ratio) ||
            (ratio!=-1 && (ratio<0 || ratio>1)) || selected<-1 ||
            (selected>=0 && static_cast<std::size_t>(selected)>=ids_.size()) || kind<0 || kind>2 ||
            (kind==2 && (!std::isfinite(width) || width<=0)))
            throw std::invalid_argument("Invalid planar polyline simplification parameters");
        if (auxiliary_ && kind!=0)
            throw std::invalid_argument("Scaled and hybrid costs require non-collinear input geometry");
        if (network_.dimension()!=2) return 0;

        const auto threshold=kind==0 ? CGAL::square(Kernel::FT(tolerance)) : Kernel::FT(tolerance);
        const PS::Stop_below_count_threshold count_stop(static_cast<std::size_t>(count));
        const PS::Stop_below_count_ratio_threshold ratio_stop(ratio);
        const auto stop=[&](const auto& graph,auto vertex,const auto& cost,std::size_t initial,std::size_t current) {
            return cost>threshold ||
                (count>0 && count_stop(graph,vertex,cost,initial-auxiliary_,current-auxiliary_)) ||
                (ratio>=0 && ratio_stop(graph,vertex,cost,initial-auxiliary_,current-auxiliary_));
        };
        std::vector<Network::Vertex_handle> temporary;
        // CGAL 的单约束队列可能仍删除共有的度二点。显式保护其它原始约束。
        if (selected>=0) {
            for (std::size_t i=0;i<ids_.size();++i) if (i!=static_cast<std::size_t>(selected)) {
                for (const auto& h:network_.vertices_in_constraint(ids_[i])) if (h->is_removable()) {
                    temporary.push_back(h);
                    h->set_removable(false);
                }
            }
        }
        const auto invoke=[&](const auto& cost) {
            if (selected>=0) return PS::simplify(network_,ids_[selected],cost,stop,!keep_history);
            return PS::simplify(network_,cost,stop,!keep_history);
        };
        try {
            const auto count_removed=kind==0 ? invoke(PS::Squared_distance_cost()) :
                kind==1 ? invoke(PS::Scaled_squared_distance_cost()) :
                invoke(PS::Hybrid_squared_distance_cost<Kernel::FT>(Kernel::FT(width)));
            for (auto v:temporary) v->set_removable(true);
            return count_removed;
        } catch (...) {
            valid_=false;
            throw;
        }
    }

    std::tuple<Matrix,Eigen::VectorXi> geometry() const
    {
        check();
        const auto& network=network_;
        const auto& closed=closed_;
        const auto& ids=ids_;
        std::vector<Point> rounded;
        std::map<Point, Point> rounded_to_exact;
        bool rounded_any = false;
        Eigen::VectorXi ranges(closed.size()+1);
        ranges[0] = 0;
        for (Eigen::Index i = 0; i < closed.size(); ++i) {
            auto span = network.vertices_in_constraint(ids[i]);
            if (span.size() < static_cast<std::size_t>(closed[i] ? 4 : 2)) {
                throw std::runtime_error("Planar simplification removed an entire polyline");
            }
            auto it = span.begin();
            const auto size = span.size() - closed[i];
            for (std::size_t j = 0; j < size; ++j, ++it) {
                const auto& p = (*it)->point();
                const double x = CGAL::to_double(p.x()), y = CGAL::to_double(p.y());
                if (!std::isfinite(x) || !std::isfinite(y)) {
                    throw std::overflow_error("Simplified coordinates exceed float64 range");
                }
                const Point q(x, y);
                auto [entry, inserted] = rounded_to_exact.emplace(q, p);
                if (!inserted && entry->second != p) {
                    throw std::runtime_error("Rounding merged distinct planar vertices");
                }
                rounded_any |= q != p;
                rounded.push_back(q);
            }
            if (rounded.size() >= static_cast<std::size_t>((std::numeric_limits<int>::max)())) {
                throw std::overflow_error("Simplified polylines exceed the index limit");
            }
            ranges[i + 1] = static_cast<int>(rounded.size());
        }
        if (rounded_any) {
            verify_rounded_network(rounded, ranges, closed, rounded_to_exact.size());
        }
        Matrix out(rounded.size(), 2);
        for (std::size_t i = 0; i < rounded.size(); ++i) {
            out.row(i) << CGAL::to_double(rounded[i].x()), CGAL::to_double(rounded[i].y());
        }
        if (holed_) validate_planar_simplification_region(out,ranges);
        return {std::move(out), std::move(ranges)};
    }

    std::tuple<Matrix,Eigen::VectorXi> history() const
    {
        check();
        std::vector<Point> all;
        Eigen::VectorXi offsets(ids_.size()+1);
        offsets[0]=0;
        for (std::size_t i=0;i<ids_.size();++i) {
            const auto row=network_.points_in_constraint(ids_[i]);
            const auto start=all.size();
            all.insert(all.end(),row.begin(),row.end());
            if (closed_[i] && all.size()>start+1 && all[start]==all.back()) all.pop_back();
            if (all.size()>=(std::numeric_limits<int>::max)())
                throw std::overflow_error("Polyline history exceeds the index limit");
            offsets[i+1]=static_cast<int>(all.size());
        }
        Matrix output(all.size(),2);
        for (std::size_t i=0;i<all.size();++i) {
            output.row(i)<<CGAL::to_double(all[i].x()),CGAL::to_double(all[i].y());
            if (!output.row(i).allFinite()) throw std::overflow_error("Polyline history exceeds float64 range");
        }
        return {std::move(output),std::move(offsets)};
    }
};

std::tuple<Matrix,Eigen::VectorXi> simplify(Rows points,Ints offsets,Ints closed,double tolerance,int count)
{
    // 保留原无状态入口与容差等号处理。
    Simplifier state(points,offsets,closed,Eigen::VectorXi(0),false);
    state.run(tolerance,count,-1,-1,0,1,false);
    return state.geometry();
}

} // namespace

NB_MODULE(_planar_polyline_simplification, m)
{
    using namespace nanobind::literals;
    m.def("simplify", &simplify, "points"_a, "offsets"_a, "closed"_a, "tolerance"_a, "target_vertex_count"_a = 0);
    nb::class_<Simplifier>(m,"PlanarPolylineSimplifier")
        .def(nb::init<Rows,Ints,Ints,Ints,bool>(),"points"_a,"offsets"_a,"closed"_a,"protected_ids"_a,"holed"_a)
        .def("simplify",&Simplifier::run,"tolerance"_a,"count"_a,"ratio"_a,"selected"_a,
             "kind"_a,"width"_a,"keep_history"_a)
        .def("get_geometry",&Simplifier::geometry)
        .def("get_history",&Simplifier::history);
}
