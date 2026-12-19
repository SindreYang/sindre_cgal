// 与现有一次性几何输出独立的原生可编辑点 Voronoi 适配器。
#include "voronoi_topology_2.h"
#include <CGAL/Delaunay_triangulation_2.h>
#include <CGAL/Delaunay_triangulation_adaptation_policies_2.h>
#include <CGAL/Delaunay_triangulation_adaptation_traits_2.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Identity_policy_2.h>
#include <set>
#include <variant>

namespace {
using namespace voronoi_topology;
using K=CGAL::Exact_predicates_exact_constructions_kernel;
using DT=CGAL::Delaunay_triangulation_2<K>;
using AT=CGAL::Delaunay_triangulation_adaptation_traits_2<DT>;
using Cached=CGAL::Voronoi_diagram_2<DT,AT,CGAL::Delaunay_triangulation_caching_degeneracy_removal_policy_2<DT>>;
using Uncached=CGAL::Voronoi_diagram_2<DT,AT,CGAL::Delaunay_triangulation_degeneracy_removal_policy_2<DT>>;
using Identity=CGAL::Voronoi_diagram_2<DT,AT,CGAL::Identity_policy_2<DT,AT>>;
using Point=K::Point_2;

class EditableVoronoi2 {
    std::map<Point,int,K::Less_xy_2> ids_;
    Eigen::VectorXi representatives_;
    std::variant<Cached,Uncached,Identity> diagram_;
    int next_=0;

    auto id() const { return [this](const auto& dual) { return ids_.at(dual->point()); }; }

    static void validate(const Matrix& rows)
    {
        if (rows.cols()!=2 || !rows.allFinite() || rows.rows()>=(std::numeric_limits<int>::max)())
            throw std::invalid_argument("Expected finite XY sites with int32 indices");
    }

public:
    EditableVoronoi2(const Matrix& points,int policy)
    {
        validate(points);
        if (policy<0 || policy>2) throw std::invalid_argument("Unknown native Voronoi degeneracy policy");
        representatives_.resize(points.rows());
        std::vector<Point> unique;
        for (Eigen::Index i=0;i<points.rows();++i) {
            const Point p(points(i,0),points(i,1));
            const auto [it,added]=ids_.emplace(p,static_cast<int>(i));
            if (added) unique.push_back(p);
            representatives_(i)=it->second;
        }
        next_=static_cast<int>(points.rows());
        DT graph(unique.begin(),unique.end());
        if (policy==0) diagram_.emplace<0>(graph,true);
        else if (policy==1) diagram_.emplace<1>(graph,true);
        else diagram_.emplace<2>(graph,true);
    }

    int insert(const Matrix& single)
    {
        validate(single);
        if (single.rows()!=1) throw std::invalid_argument("Expected one XY Voronoi site");
        const Point p(single(0,0),single(0,1));
        const auto it=ids_.find(p);
        if (it!=ids_.end()) return it->second;
        if (next_==(std::numeric_limits<int>::max)()) throw std::overflow_error("Voronoi site ID capacity exhausted");
        const auto inserted=std::visit([&](auto& diagram) {
            return diagram.insert(p)!=typename std::decay_t<decltype(diagram)>::Face_handle{};
        },diagram_);
        if (!inserted) throw std::runtime_error("Native Voronoi could not insert site");
        ids_.emplace(p,next_);
        return next_++;
    }

    Eigen::VectorXi representatives() const { return representatives_; }

    bool is_valid() const
    {
        return std::visit([](const auto& diagram) { return diagram.is_valid(); },diagram_);
    }

    auto geometry() const
    {
        return std::visit([this](const auto& diagram) { return topology(diagram,id()); },diagram_);
    }

    auto locate(const Matrix& queries) const
    {
        validate(queries);
        Eigen::VectorXi dimensions=Eigen::VectorXi::Constant(queries.rows(),-1), offsets(queries.rows()+1);
        std::vector<int> sites;
        offsets(0)=0;
        std::visit([&](const auto& diagram) {
            using VD=std::decay_t<decltype(diagram)>;
            using Face=typename VD::Face_handle;
            using Edge=typename VD::Halfedge_handle;
            using Vertex=typename VD::Vertex_handle;
            const auto get_id=id();
            for (Eigen::Index i=0;i<queries.rows();++i) {
                if (!ids_.empty()) {
                    const auto location=diagram.locate(Point(queries(i,0),queries(i,1)));
                    std::set<int> hit;
                    if (const auto* face=std::get_if<Face>(&location)) {
                        dimensions(i)=2;
                        hit.insert(get_id((*face)->dual()));
                    } else if (const auto* edge=std::get_if<Edge>(&location)) {
                        dimensions(i)=1;
                        hit.insert(get_id((*edge)->up()));
                        hit.insert(get_id((*edge)->down()));
                    } else if (const auto* vertex=std::get_if<Vertex>(&location)) {
                        dimensions(i)=0;
                        auto it=(*vertex)->incident_halfedges(),end=it;
                        do {
                            hit.insert(get_id(it->up()));
                            hit.insert(get_id(it->down()));
                        } while (++it!=end);
                    }
                    if (sites.size()+hit.size()>static_cast<std::size_t>((std::numeric_limits<int>::max)()))
                        throw std::overflow_error("Too many Voronoi query site references");
                    sites.insert(sites.end(),hit.begin(),hit.end());
                }
                offsets(i+1)=static_cast<int>(sites.size());
            }
        },diagram_);
        Eigen::VectorXi values(sites.size());
        std::copy(sites.begin(),sites.end(),values.data());
        return std::make_tuple(std::move(dimensions),std::move(offsets),std::move(values));
    }
};
} // namespace

NB_MODULE(_voronoi_mutation_2,m)
{
    nb::class_<EditableVoronoi2>(m,"EditableVoronoi2")
        .def(nb::init<const Matrix&,int>())
        .def("get_topology",&EditableVoronoi2::geometry)
        .def("is_valid",&EditableVoronoi2::is_valid)
        .def("get_representatives",&EditableVoronoi2::representatives)
        .def("locate",&EditableVoronoi2::locate)
        .def("insert",&EditableVoronoi2::insert);
}
