// CGAL PMP 原生单边/边界测量、同向配对、离散曲率和多边形法线。
#include "checked_mesh_query.h"
#include <CGAL/Polygon_2_algorithms.h>
#include <CGAL/Polygon_mesh_processing/compute_normal.h>
#include <CGAL/Polygon_mesh_processing/curvature.h>
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/Polygon_mesh_processing/measure.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <set>

namespace {
using namespace mesh_query;
namespace PMP=CGAL::Polygon_mesh_processing;
using V=Mesh::Vertex_index;
using H=Mesh::Halfedge_index;
using F=Mesh::Face_index;
using I=compas::RowMatrixXi;
using D=compas::RowMatrixXd;
using Vector=Eigen::VectorXd;
using IDs=Eigen::VectorXi;
using P=compas::Point;
using P2=compas::Kernel::Point_2;
using K=compas::Kernel;

constexpr auto limit=(std::numeric_limits<int>::max)();
constexpr double minimum_squared_area=1e-24;

Mesh checked_mesh(VRef v,FRef f)
{
    if (f.rows()>limit/3)
        throw std::invalid_argument("Triangle count exceeds 32-bit mesh capacity");
    return make_query_mesh(v,f);
}

H edge(const Mesh& mesh,int a,int b)
{
    if (a<0 || b<0 || std::size_t(a)>=mesh.number_of_vertices() ||
        std::size_t(b)>=mesh.number_of_vertices() || a==b)
        throw std::invalid_argument("Edge must contain two distinct original vertex rows");
    const auto h=mesh.halfedge(V(a),V(b));
    if (h==Mesh::null_halfedge())
        throw std::invalid_argument("Requested edge is not present in the mesh");
    return h;
}

double positive(double x)
{
    if (!std::isfinite(x) || !(x>0.))
        throw std::overflow_error("Mesh measure is not representable as a positive float64");
    return x;
}

Vector edge_lengths(VRef v,FRef f,FRef requested,bool squared)
{
    if (requested.cols()!=2 || requested.rows()>limit)
        throw std::invalid_argument("Expected (K,2) edge vertex rows");
    const auto mesh=checked_mesh(v,f);
    Vector result(requested.rows());
    for (Eigen::Index i=0;i<requested.rows();++i) {
        const auto h=edge(mesh,requested(i,0),requested(i,1));
        result(i)=positive(squared ? PMP::squared_edge_length(h,mesh) : PMP::edge_length(h,mesh));
    }
    return result;
}

double boundary_length(VRef v,FRef f,int a,int b)
{
    const auto mesh=checked_mesh(v,f);
    auto h=edge(mesh,a,b);
    if (!mesh.is_border(h)) h=mesh.opposite(h);
    if (!mesh.is_border(h))
        throw std::invalid_argument("Requested edge is not on a boundary");
    return positive(PMP::face_border_length(h,mesh));
}

std::tuple<double,IDs> longest_boundary(VRef v,FRef f)
{
    const auto mesh=checked_mesh(v,f);
    const auto [h,length]=PMP::longest_border(mesh);
    if (!std::isfinite(length))
        throw std::overflow_error("Boundary length is not representable");
    if (h==Mesh::null_halfedge()) {
        for (auto e:mesh.edges()) {
            if (mesh.is_border(e))
                throw std::overflow_error("Boundary length collapsed at float64 precision");
        }
        return {0.,IDs(0)};
    }
    IDs along(2);
    along << mesh.source(h).idx(),mesh.target(h).idx();
    return {length,std::move(along)};
}

Vector squared_face_areas(VRef v,FRef f)
{
    const auto mesh=checked_mesh(v,f);
    Vector result(f.rows());
    for (auto face:mesh.faces()) result(face.idx())=positive(PMP::squared_face_area(face,mesh));
    return result;
}

// 与原世界点等比换算，以避免 native 构造距离/曲率时丢失全部有效数字。
double condition_points(Mesh& mesh,VRef v)
{
    if (v.rows()==0) return 1.;
    const Eigen::Vector3d lower=v.colwise().minCoeff().transpose();
    const Eigen::Vector3d span=v.colwise().maxCoeff().transpose()-lower;
    const double scale=span.maxCoeff();
    if (!span.allFinite() || !(scale>0.))
        throw std::invalid_argument("Mesh extent cannot be represented at a common scale");
    for (auto id:mesh.vertices()) {
        const Eigen::Vector3d p=(v.row(id.idx()).transpose()-lower)/scale;
        mesh.point(id)=P(p.x(),p.y(),p.z());
    }
    return scale;
}

double condition_triangles(Mesh& mesh,VRef v)
{
    if (!mesh.number_of_faces()) return 1.;
    const double scale=condition_points(mesh,v);
    for (auto f:mesh.faces()) {
        const H h=mesh.halfedge(f);
        const auto& a=mesh.point(mesh.source(h));
        const auto& b=mesh.point(mesh.target(h));
        const auto& c=mesh.point(mesh.target(mesh.next(h)));
        if (!(CGAL::squared_area(a,b,c)>minimum_squared_area))
            throw std::invalid_argument("Triangle is numerically degenerate at the mesh scale");
    }
    return scale;
}

Vector face_aspects(VRef v,FRef f)
{
    auto mesh=checked_mesh(v,f);
    condition_triangles(mesh,v);
    Vector result(f.rows());
    for (auto face:mesh.faces()) result(face.idx())=positive(PMP::face_aspect_ratio(face,mesh));
    return result;
}

// 原生 match_faces 的单值 map 会丢失同向且重合的多重面；不让这种输入静默丢面。
void validate_correspondence_faces(const Mesh& mesh)
{
    std::set<std::array<P,3>> distinct;
    for (auto f:mesh.faces()) {
        const auto h=mesh.halfedge(f);
        std::array<P,3> ring{mesh.point(mesh.source(h)),mesh.point(mesh.target(h)),
                            mesh.point(mesh.target(mesh.next(h)))};
        std::rotate(ring.begin(),std::min_element(ring.begin(),ring.end()),ring.end());
        if (!distinct.insert(ring).second)
            throw std::invalid_argument("Ambiguous repeated same-orientation face");
    }
}

std::tuple<I,IDs,IDs> match_faces(VRef a,FRef fa,VRef b,FRef fb)
{
    const auto left=checked_mesh(a,fa), right=checked_mesh(b,fb);
    validate_correspondence_faces(left);
    validate_correspondence_faces(right);
    std::vector<std::pair<F,F>> same;
    std::vector<F> left_only,right_only;
    PMP::match_faces(left,right,std::back_inserter(same),std::back_inserter(left_only),
                     std::back_inserter(right_only));
    if (same.size()+left_only.size()!=left.number_of_faces() ||
        same.size()+right_only.size()!=right.number_of_faces())
        throw std::runtime_error("CGAL face matching did not partition the original face rows");
    std::sort(same.begin(),same.end());
    std::sort(left_only.begin(),left_only.end());
    std::sort(right_only.begin(),right_only.end());
    I matches(same.size(),2);
    IDs l(left_only.size()),r(right_only.size());
    for (std::size_t i=0;i<same.size();++i) matches.row(i)<<same[i].first.idx(),same[i].second.idx();
    for (std::size_t i=0;i<left_only.size();++i) l(i)=left_only[i].idx();
    for (std::size_t i=0;i<right_only.size();++i) r(i)=right_only[i].idx();
    return {std::move(matches),std::move(l),std::move(r)};
}

Vector vertex_measure(VRef v,FRef f,int mode)
{
    if (mode<0 || mode>2) throw std::invalid_argument("Unknown vertex measure");
    auto mesh=checked_mesh(v,f);
    std::vector<H> singular;
    PMP::non_manifold_vertices(mesh,std::back_inserter(singular));
    if (!singular.empty())
        throw std::invalid_argument("Vertex measures require a manifold vertex fan");
    const double scale=condition_triangles(mesh,v);
    Vector result(v.rows());
    const auto nan=std::numeric_limits<double>::quiet_NaN();
    for (auto i:mesh.vertices()) {
        if (mesh.is_isolated(i) || (mode && mesh.is_border(i))) {
            result(i.idx())=mode ? nan : 0.;
            continue;
        }
        double x=0.;
        if (mode==0) x=PMP::angle_sum(i,mesh);
        else if (mode==1) x=PMP::discrete_Gaussian_curvature(i,mesh)/scale/scale;
        else x=PMP::discrete_mean_curvature(i,mesh)/scale;
        if (!std::isfinite(x)) throw std::overflow_error("Vertex measure is not representable");
        result(i.idx())=x;
    }
    return result;
}

void validate_polygon(const Mesh& mesh,const std::vector<V>& polygon)
{
    std::set<P> unique;
    for (auto v:polygon) {
        if (!unique.insert(mesh.point(v)).second)
            throw std::invalid_argument("Polygon vertices must have distinct positions");
    }
    const auto& a=mesh.point(polygon[0]);
    const auto& b=mesh.point(polygon[1]);
    auto c=polygon.begin()+2;
    while (c!=polygon.end() && CGAL::collinear(a,b,mesh.point(*c))) ++c;
    if (c==polygon.end())
        throw std::invalid_argument("Degenerate polygon");
    // 原坐标上的精确谓词；不要在浮点等比换算之后重新要求严格共面。
    const auto projected=[](const P& p,int i) -> P2 {
        if (i==0) return {p.y(),p.z()};
        if (i==1) return {p.x(),p.z()};
        return {p.x(),p.y()};
    };
    int drop=0;
    while (drop<3 && CGAL::orientation(projected(a,drop),projected(b,drop),
                                       projected(mesh.point(*c),drop))==CGAL::COLLINEAR) ++drop;
    if (drop==3) throw std::invalid_argument("Degenerate polygon projection");
    std::vector<P2> projection;
    projection.reserve(polygon.size());
    for (auto v:polygon) {
        const auto& p=mesh.point(v);
        if (!CGAL::coplanar(a,b,mesh.point(*c),p))
            throw std::invalid_argument("Expected a planar polygon face");
        projection.push_back(projected(p,drop));
    }
    if (!CGAL::is_simple_2(projection.begin(),projection.end(),K{}))
        throw std::invalid_argument("Polygon boundary must be simple");
}

std::tuple<D,D> polygon_normals(VRef v,const IDs& offsets,const IDs& corners)
{
    if (v.cols()!=3 || !v.allFinite() || v.rows()>limit || offsets.size()==0 || offsets.size()>limit ||
        offsets(0)!=0 || offsets(offsets.size()-1)!=corners.size())
        throw std::invalid_argument("Expected finite polygon vertices and valid packed faces");
    Mesh mesh;
    for (Eigen::Index i=0;i<v.rows();++i) mesh.add_vertex(P(v(i,0),v(i,1),v(i,2)));
    for (Eigen::Index i=1;i<offsets.size();++i) {
        const Eigen::Index begin=offsets(i-1), end=offsets(i);
        if (begin<0 || end<begin || end>corners.size() || end-begin<3)
            throw std::invalid_argument("Each polygon needs at least three original vertex rows");
        std::vector<V> polygon;
        std::set<int> unique;
        for (auto j=begin;j<end;++j) {
            const int id=corners(j);
            if (id<0 || id>=v.rows() || !unique.insert(id).second)
                throw std::invalid_argument("Invalid or repeated polygon vertex row");
            polygon.emplace_back(id);
        }
        validate_polygon(mesh,polygon);
        if (mesh.add_face(polygon)==Mesh::null_face())
            throw std::invalid_argument("Polygon insertion rejected due to inconsistent topology");
    }
    const auto zero=compas::Vector(CGAL::NULL_VECTOR);
    auto face_normals=mesh.add_property_map<F,compas::Vector>("f:polygon_normal",zero).first;
    auto vertex_normals=mesh.add_property_map<V,compas::Vector>("v:polygon_normal",zero).first;
    if (mesh.number_of_faces()) {
        condition_points(mesh,v);
        PMP::compute_normals(mesh,vertex_normals,face_normals);
    }
    D fn(mesh.number_of_faces(),3),vn(v.rows(),3);
    for (auto f:mesh.faces()) {
        const auto n=face_normals[f];
        if (n==CGAL::NULL_VECTOR)
            throw std::overflow_error("Polygon normal collapsed at float64 precision");
        fn.row(f.idx())<<n.x(),n.y(),n.z();
    }
    for (auto id:mesh.vertices()) {
        const auto n=vertex_normals[id];
        vn.row(id.idx())<<n.x(),n.y(),n.z();
    }
    if (!fn.allFinite() || !vn.allFinite()) throw std::overflow_error("Normal is not finite");
    return {std::move(fn),std::move(vn)};
}
}

void bind_mesh_metrics(nb::module_& m)
{
    m.def("edge_lengths",&edge_lengths,nb::call_guard<nb::gil_scoped_release>());
    m.def("boundary_length",&boundary_length,nb::call_guard<nb::gil_scoped_release>());
    m.def("longest_boundary",&longest_boundary,nb::call_guard<nb::gil_scoped_release>());
    m.def("squared_face_areas",&squared_face_areas,nb::call_guard<nb::gil_scoped_release>());
    m.def("face_aspects",&face_aspects,nb::call_guard<nb::gil_scoped_release>());
    m.def("match_faces",&match_faces,nb::call_guard<nb::gil_scoped_release>());
    m.def("vertex_measure",&vertex_measure,nb::call_guard<nb::gil_scoped_release>());
    m.def("polygon_normals",&polygon_normals,nb::call_guard<nb::gil_scoped_release>());
}
