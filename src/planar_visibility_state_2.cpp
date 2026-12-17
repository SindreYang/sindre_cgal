// 原生可复用可见域查询：边界扇区、保留针状边及重复到达边界顶点的排列面。
#include "planar_region.h"
#include "planar_segments.h"
#include <CGAL/Arr_naive_point_location.h>
#include <CGAL/Arr_segment_traits_2.h>
#include <CGAL/Arrangement_2.h>
#include <CGAL/Rotational_sweep_visibility_2.h>
#include <CGAL/Simple_polygon_visibility_2.h>
#include <CGAL/Triangular_expansion_visibility_2.h>
#include <functional>
#include <memory>
#include <variant>

namespace {
using namespace planar;
using Traits=CGAL::Arr_segment_traits_2<Kernel>;
using Arrangement=CGAL::Arrangement_2<Traits>;
using Edge=Arrangement::Halfedge_const_handle;
using Face=Arrangement::Face_const_handle;
using Vertex=Arrangement::Vertex_const_handle;

void read_query(const Matrix& coords,bool optional)
{
    if (coords.cols()!=2 || (coords.rows()!=1 && !(optional && coords.rows()==0)) || !coords.allFinite())
        throw std::invalid_argument("Expected a finite XY visibility query or incoming source");
}

bool same_direction(Edge h,const Segment& segment)
{
    const auto& a=h->source()->point();
    const auto& b=h->target()->point();
    const auto cmp=Kernel().compare_xy_2_object();
    return segment.has_on(a) && segment.has_on(b) && cmp(a,b)==cmp(segment.source(),segment.target());
}

class PlanarVisibilitySession {
    Arrangement env_;
    Face domain_;
    int method_;
    bool regularized_;
    std::function<Arrangement::Face_handle(const Point&,Face,Edge,Arrangement&)> solve_;

    template<class Engine>
    void bind_engine()
    {
        const auto instance=std::make_shared<Engine>(env_);
        solve_=[instance](const Point& q,Face face,Edge edge,Arrangement& output) {
            if (edge!=Edge{}) return instance->compute_visibility(q,edge,output);
            return instance->compute_visibility(q,face,output);
        };
    }

    template<class Tag>
    void configure()
    {
        if (method_==0) bind_engine<CGAL::Triangular_expansion_visibility_2<Arrangement,Tag>>();
        else if (method_==1) bind_engine<CGAL::Rotational_sweep_visibility_2<Arrangement,Tag>>();
        else if (method_==2) bind_engine<CGAL::Simple_polygon_visibility_2<Arrangement,Tag>>();
        else throw std::invalid_argument("Unknown native visibility method");
    }

    bool allowed(Face face) const
    {
        return face!=Face{} && !face->is_unbounded() && (domain_==Face{} || domain_==face);
    }

    auto locate(const Point& q,const Matrix& source) const
    {
        const auto location=CGAL::Arr_naive_point_location<Arrangement>(env_).locate(q);
        if (const auto* face=std::get_if<Face>(&location)) {
            if (source.rows()!=0) throw std::invalid_argument("An incoming sector is only used on the boundary");
            if (!allowed(*face)) throw std::invalid_argument("Visibility query is outside a permitted bounded face");
            return std::make_pair(*face,Edge{});
        }
        std::vector<Edge> options;
        if (const auto* edge=std::get_if<Edge>(&location)) {
            if (allowed((*edge)->face())) options.push_back(*edge);
            if (allowed((*edge)->twin()->face())) options.push_back((*edge)->twin());
        } else {
            const auto vertex=std::get<Vertex>(location);
            if (!vertex->is_isolated()) {
                auto start=vertex->incident_halfedges(), halfedge=start;
                do {
                    if (allowed(halfedge->face())) options.push_back(halfedge);
                } while (++halfedge!=start);
            }
        }
        if (source.rows()!=0) {
            const Point start(source(0,0),source(0,1));
            options.erase(std::remove_if(options.begin(),options.end(),[&](const auto& option) {
                return option->source()->point()!=start;
            }),options.end());
        }
        if (options.empty()) throw std::invalid_argument("No permitted visibility sector matches this boundary or incoming source");
        if (options.size()!=1) throw std::invalid_argument("Ambiguous visibility sector: give one incoming halfedge source");
        return std::make_pair(Face(options.front()->face()),options.front());
    }

public:
    PlanarVisibilitySession(nb::iterable rows,const Matrix& curves,bool from_segments,int method,bool regularized)
        :method_(method),regularized_(regularized)
    {
        std::vector<Segment> boundary;
        if (from_segments) {
            boundary=read_segments(curves);
            if (boundary.empty()) throw std::invalid_argument("Visibility arrangement requires boundary segments");
        } else {
            RegionRows coords;
            for (const auto row:rows) coords.push_back(nb::cast<Matrix>(row));
            const auto region=read_region(coords);
            if (method_==2 && region.number_of_holes()!=0)
                throw std::invalid_argument("Simple polygon visibility does not take explicit holes");
            const auto append=[&](const Ring& ring) {
                boundary.insert(boundary.end(),ring.edges_begin(),ring.edges_end());
            };
            append(region.outer_boundary());
            for (auto it=region.holes_begin();it!=region.holes_end();++it) append(*it);
        }
        CGAL::insert(env_,boundary.begin(),boundary.end());
        if (!from_segments) {
            for (auto it=env_.halfedges_begin();it!=env_.halfedges_end();++it) {
                const Edge h=it;
                if (!same_direction(h,boundary.front())) continue;
                domain_=h->face();
                break;
            }
            if (!allowed(domain_)) throw std::logic_error("Cannot locate the intended visibility face");
        }
        if (regularized_) configure<CGAL::Tag_true>();
        else configure<CGAL::Tag_false>();
    }

    auto query(const Matrix& coords,const Matrix& source) const
    {
        read_query(coords,false);
        read_query(source,true);
        const Point q(coords(0,0),coords(0,1));
        const auto [face,edge]=locate(q,source);
        if (method_==2 && (face->number_of_outer_ccbs()!=1 || face->number_of_inner_ccbs()!=0))
            throw std::invalid_argument("Simple visibility requires a bounded face without an inner CCB");
        Arrangement output;
        const auto visible=solve_(q,face,edge,output);
        if (visible==Arrangement::Face_handle{} || visible->is_unbounded() || visible->number_of_outer_ccbs()!=1)
            throw std::runtime_error("Unexpected native visibility face topology");
        Ring ring;
        auto start=visible->outer_ccb(),it=start;
        do {
            if (it->face()!=it->twin()->face()) ring.push_back(it->source()->point());
        } while (++it!=start);
        if (ring.size()<3 || !ring.is_simple() || ring.orientation()==CGAL::COLLINEAR)
            throw std::runtime_error("CGAL visibility result has no simple positive-area boundary");
        if (ring.orientation()!=CGAL::COUNTERCLOCKWISE) ring.reverse_orientation();
        const auto contour=write_ring(ring);
        const auto rounded_ring=read_ring(contour);
        if (!rounded_ring.is_simple() || rounded_ring.orientation()!=CGAL::COUNTERCLOCKWISE)
            throw std::overflow_error("Visibility boundary cannot remain positively oriented at float64 precision");

        std::vector<Segment> antennas;
        if (!regularized_)
            for (auto e=output.edges_begin();e!=output.edges_end();++e)
                if (e->face()==e->twin()->face())
                    antennas.emplace_back(e->source()->point(),e->target()->point());
        Matrix needles(antennas.size(),4);
        RoundedVertices rounded;
        for (const auto& p:ring) rounded(p);
        for (Eigen::Index i=0;i<needles.rows();++i) {
            const auto [x,y]=rounded(antennas[i].source());
            const auto [a,b]=rounded(antennas[i].target());
            needles.row(i)<<x,y,a,b;
        }
        return std::make_tuple(contour,std::move(needles));
    }
};
} // namespace

NB_MODULE(_planar_visibility_state_2,m)
{
    nb::class_<PlanarVisibilitySession>(m,"PlanarVisibilitySession")
        .def(nb::init<nb::iterable,const Matrix&,bool,int,bool>())
        .def("query",&PlanarVisibilitySession::query);
}
