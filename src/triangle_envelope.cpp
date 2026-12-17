// 精确三维三角形上下包络；输出投影图与源面归属。
#include <nanobind/nanobind.h>
#include <nanobind/eigen/dense.h>
#include <nanobind/stl/tuple.h>
#include <Eigen/Core>
#include <CGAL/Arr_walk_along_line_point_location.h>
#include <CGAL/Cartesian.h>
#include <CGAL/Env_surface_data_traits_3.h>
#include <CGAL/Env_triangle_traits_3.h>
#include <CGAL/Exact_rational.h>
#include <CGAL/envelope_3.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <tuple>
#include <variant>
#include <vector>

namespace nb=nanobind;
using namespace nb::literals;

namespace {
using FT=CGAL::Exact_rational;
using K=CGAL::Cartesian<FT>;
using Point=K::Point_2;
using Triangle=CGAL::Env_triangle_traits_3<K>::Surface_3;
using Traits=CGAL::Env_surface_data_traits_3<CGAL::Env_triangle_traits_3<K>,int>;
using Diagram=CGAL::Envelope_diagram_2<Traits>;
using MatrixD=Eigen::Matrix<double,Eigen::Dynamic,Eigen::Dynamic,Eigen::RowMajor>;
using MatrixI=Eigen::Matrix<int,Eigen::Dynamic,Eigen::Dynamic,Eigen::RowMajor>;
using Rows=Eigen::Ref<const MatrixD>;
using IndexRows=Eigen::Ref<const MatrixI>;

double finite(const FT& x)
{
    const double d=CGAL::to_double(x);
    if (!std::isfinite(d)) throw std::overflow_error("Exact envelope coordinate exceeds float64 range");
    return d;
}

template<class List>
auto csr(const List& sources)
{
    Eigen::VectorXi offsets(sources.size()+1);
    std::vector<int> flat;
    offsets[0]=0;
    for (std::size_t i=0;i<sources.size();++i) {
        if (sources[i].size()>static_cast<std::size_t>((std::numeric_limits<int>::max)())-flat.size())
            throw std::overflow_error("Too many triangle source references for int32 offsets");
        flat.insert(flat.end(),sources[i].begin(),sources[i].end());
        offsets[i+1]=static_cast<int>(flat.size());
    }
    Eigen::VectorXi ids(flat.size());
    std::copy(flat.begin(),flat.end(),ids.data());
    return std::make_tuple(std::move(offsets),std::move(ids));
}

template<class Feature>
std::vector<int> labels(const Feature& item)
{
    std::vector<int> ids;
    for (auto it=item.surfaces_begin();it!=item.surfaces_end();++it) ids.push_back(it->data());
    std::sort(ids.begin(),ids.end());
    ids.erase(std::unique(ids.begin(),ids.end()),ids.end());
    return ids;
}

struct PointLess {
    bool operator()(const Point& a,const Point& b) const {return CGAL::compare_xy(a,b)==CGAL::SMALLER;}
};

// 查询时要保留原曲面：垂直三角形的投影上一点对应一个高度区间。
struct Height {
    std::array<K::Point_3,3> vertices;
    std::optional<K::Plane_3> plane;
    bool segment=false;

    FT at(const Point& p,bool upper) const
    {
        if (plane && plane->c()!=0)
            return -(plane->a()*p.x()+plane->b()*p.y()+plane->d())/plane->c();
        std::optional<FT> extreme;
        auto record=[&](const FT& z) {
            if (!extreme || (upper ? z>*extreme : z<*extreme)) extreme=z;
        };
        for (int j=0;j<(segment ? 1 : 3);++j) {
            const auto& a=vertices[j];
            const auto& b=vertices[(j+1)%3];
            const Point axy(a.x(),a.y()),bxy(b.x(),b.y());
            if (axy==bxy) {
                if (p==axy) {record(a.z());record(b.z());}
                continue;
            }
            if (!K::Segment_2(axy,bxy).has_on(p)) continue;
            const FT scale=a.x()==b.x() ? (p.y()-a.y())/(b.y()-a.y()) : (p.x()-a.x())/(b.x()-a.x());
            record(a.z()+scale*(b.z()-a.z()));
        }
        if (!extreme) throw std::runtime_error("Native envelope source does not cover the query");
        return *extreme;
    }
};

class TriangleEnvelope3 {
    Diagram diagram_;
    std::vector<Height> heights_;
    bool upper_;

public:
    TriangleEnvelope3(Rows vertices,IndexRows faces,bool upper,bool allow_vertical,
                      bool xy_monotone,IndexRows segments)
        : upper_(upper)
    {
        constexpr int cap=(std::numeric_limits<int>::max)();
        if (vertices.cols()!=3 || faces.cols()!=3 || segments.cols()!=2 || !vertices.allFinite()
            || vertices.rows()>cap || faces.rows()>cap || segments.rows()>cap-faces.rows())
            throw std::invalid_argument("Expected finite Nx3 vertices with int32 surface indices");
        if (!xy_monotone && segments.rows()!=0)
            throw std::invalid_argument("Explicit 3D segments require the predecomposed XY-monotone route");
        std::vector<K::Point_3> points;
        points.reserve(vertices.rows());
        for (Eigen::Index i=0;i<vertices.rows();++i)
            points.emplace_back(vertices(i,0),vertices(i,1),vertices(i,2));
        std::vector<Traits::Surface_3> surfaces;
        std::vector<Traits::Xy_monotone_surface_3> monotone;
        heights_.reserve(faces.rows()+segments.rows());
        if (xy_monotone) monotone.reserve(faces.rows()+segments.rows());
        else surfaces.reserve(faces.rows());
        auto vertex=[&](int i) -> const K::Point_3& {
            if (i<0 || i>=vertices.rows()) throw std::invalid_argument("Surface index exceeds the vertex array");
            return points[i];
        };
        for (Eigen::Index i=0;i<faces.rows();++i) {
            const auto& a=vertex(faces(i,0));
            const auto& b=vertex(faces(i,1));
            const auto& c=vertex(faces(i,2));
            if (CGAL::collinear(a,b,c))
                throw std::invalid_argument("Degenerate triangle cannot define a surface");
            const K::Plane_3 plane(a,b,c);
            if (plane.c()==0 && (xy_monotone || !allow_vertical))
                throw std::invalid_argument("Vertical triangle requires the general route with allow_vertical");
            heights_.push_back({{{a,b,c}},plane,false});
            if (xy_monotone) monotone.emplace_back(Triangle(a,b,c),static_cast<int>(i));
            else surfaces.emplace_back(Triangle(a,b,c),static_cast<int>(i));
        }
        for (Eigen::Index i=0;i<segments.rows();++i) {
            const auto& a=vertex(segments(i,0));
            const auto& b=vertex(segments(i,1));
            if (a.x()==b.x() && a.y()==b.y())
                throw std::invalid_argument("Predecomposed segment must have nonzero XY projection");
            const int id=static_cast<int>(heights_.size());
            heights_.push_back({{{a,b,b}},std::nullopt,true});
            monotone.emplace_back(Triangle(a,b),id);
        }
        if (!monotone.empty()) {
            if (upper) CGAL::upper_envelope_xy_monotone_3(monotone.begin(),monotone.end(),diagram_);
            else CGAL::lower_envelope_xy_monotone_3(monotone.begin(),monotone.end(),diagram_);
        } else if (!surfaces.empty()) {
            if (upper) CGAL::upper_envelope_3(surfaces.begin(),surfaces.end(),diagram_);
            else CGAL::lower_envelope_3(surfaces.begin(),surfaces.end(),diagram_);
        }
    }

    auto evaluate(Rows xy) const
    {
        if (xy.cols()!=2 || !xy.allFinite() || xy.rows()>(std::numeric_limits<int>::max)())
            throw std::invalid_argument("Expected finite Nx2 query coordinates");
        CGAL::Arr_walk_along_line_point_location<Diagram> locate(diagram_);
        Eigen::VectorXd z=Eigen::VectorXd::Constant(xy.rows(),std::numeric_limits<double>::quiet_NaN());
        Eigen::VectorXi dim=Eigen::VectorXi::Constant(xy.rows(),-1);
        std::vector<std::vector<int>> source(xy.rows());
        for (Eigen::Index i=0;i<xy.rows();++i) {
            const Point p(xy(i,0),xy(i,1));
            const auto result=locate.locate(p);
            int dimension;
            if (const auto* f=std::get_if<Diagram::Face_const_handle>(&result)) {
                dimension=2;
                source[i]=labels(**f);
            } else if (const auto* e=std::get_if<Diagram::Halfedge_const_handle>(&result)) {
                dimension=1;
                source[i]=labels(**e);
            } else if (const auto* v=std::get_if<Diagram::Vertex_const_handle>(&result)) {
                dimension=0;
                source[i]=labels(**v);
            } else throw std::runtime_error("Could not locate query in CGAL envelope diagram");
            if (!source[i].empty()) {
                dim[i]=dimension;
                z[i]=finite(heights_.at(source[i][0]).at(p,upper_));
            }
        }
        auto [offsets,ids]=csr(source);
        return std::make_tuple(std::move(z),std::move(dim),std::move(offsets),std::move(ids));
    }

    auto get_projected_vertex_sources() const
    {
        if (diagram_.number_of_vertices()>(std::numeric_limits<int>::max)())
            throw std::overflow_error("Envelope diagram exceeds int32 support");
        std::map<Point,std::vector<int>,PointLess> ordered;
        for (auto v=diagram_.vertices_begin();v!=diagram_.vertices_end();++v)
            ordered.emplace(v->point(),labels(*v));
        std::vector<std::vector<int>> source;
        source.reserve(ordered.size());
        for (auto& [point,ids]:ordered) source.push_back(std::move(ids));
        return csr(source);
    }

    auto projected_geometry() const
    {
        constexpr int cap=(std::numeric_limits<int>::max)();
        if (diagram_.number_of_vertices()>cap || diagram_.number_of_faces()>cap)
            throw std::overflow_error("Envelope diagram exceeds int32 support");
        std::map<Point,int,PointLess> vid;
        for (auto v=diagram_.vertices_begin();v!=diagram_.vertices_end();++v) vid.emplace(v->point(),-1);
        MatrixD V(vid.size(),2);
        int next=0;
        std::set<std::array<double,2>> seen;
        for (auto& [p,id]:vid) {
            id=next++;
            const std::array<double,2> xy{finite(p.x()),finite(p.y())};
            if (!seen.insert(xy).second)
                throw std::runtime_error("Distinct XY envelope vertices collapse in float64 output");
            V.row(id)<<xy[0],xy[1];
        }

        // 未覆盖域同样有图面，面 0 固定为无穷外面；边保留左右邻面，环洞无需猜测。
        std::map<const void*,int> fid;
        std::vector<std::vector<int>> face_source(diagram_.number_of_faces());
        next=1;
        for (auto f=diagram_.faces_begin();f!=diagram_.faces_end();++f) {
            const int id=f->is_unbounded()?0:next++;
            fid.emplace(static_cast<const void*>(&*f),id);
            face_source[id]=labels(*f);
        }
        struct Edge { std::array<int,4> topology; std::vector<int> source; };
        std::vector<Edge> edges;
        for (auto e=diagram_.edges_begin();e!=diagram_.edges_end();++e) {
            int a=vid.at(e->source()->point()), b=vid.at(e->target()->point());
            int left=fid.at(static_cast<const void*>(&*e->face()));
            int right=fid.at(static_cast<const void*>(&*e->twin()->face()));
            if (a>b) {std::swap(a,b);std::swap(left,right);}
            edges.push_back({{a,b,left,right},labels(*e)});
        }
        std::sort(edges.begin(),edges.end(),[](const Edge& a,const Edge& b){return a.topology<b.topology;});
        MatrixI E(edges.size(),4);
        std::vector<std::vector<int>> edge_source;
        edge_source.reserve(edges.size());
        for (std::size_t i=0;i<edges.size();++i) {
            const auto t=edges[i].topology;
            E.row(i)<<t[0],t[1],t[2],t[3];
            edge_source.push_back(std::move(edges[i].source));
        }
        auto [fo,fi]=csr(face_source);
        auto [eo,ei]=csr(edge_source);
        return std::make_tuple(std::move(V),std::move(E),std::move(fo),std::move(fi),
                               std::move(eo),std::move(ei));
    }
};
}

NB_MODULE(_triangle_envelope,m)
{
    nb::class_<TriangleEnvelope3>(m,"TriangleEnvelope3")
      .def(nb::init<Rows,IndexRows,bool,bool,bool,IndexRows>(),"vertices"_a,"faces"_a,"upper"_a,
           "allow_vertical"_a,"xy_monotone"_a,"segments"_a)
      .def("evaluate",&TriangleEnvelope3::evaluate,"xy"_a)
      .def("get_projected_geometry",&TriangleEnvelope3::projected_geometry)
      .def("get_projected_vertex_sources",&TriangleEnvelope3::get_projected_vertex_sources);
}
