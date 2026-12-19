// CGAL 切平面 Voronoi 截面的坐标、完整邻居及有限截面范围证书。
#include "neighbor_output_2.h"
#include <limits>
#include <CGAL/Regular_triangulation_2.h>
#include <CGAL/Voronoi_intersection_2_traits_3.h>
#include <CGAL/regular_neighbor_coordinates_2.h>
#include <iterator>
#include <map>

namespace {
using namespace neighbor_modes;
using Points=Eigen::Ref<const Matrix>;
using SparseResult=std::tuple<Eigen::VectorXi,Eigen::VectorXi,Eigen::VectorXd>;

void check(Points points,int columns)
{
    if (points.cols()!=columns || !points.allFinite() ||
        points.rows()>=(std::numeric_limits<int>::max)())
        throw std::invalid_argument("Expected finite surface coordinates with int32 row indices");
}

using P3=K::Point_3;
using V3=K::Vector_3;
using Traits=CGAL::Voronoi_intersection_2_traits_3<K>;
using RT=CGAL::Regular_triangulation_2<Traits>;
using Radii=Eigen::VectorXd;
using CertificateResult=std::tuple<Eigen::VectorXi,Eigen::VectorXi,Eigen::VectorXd,Eigen::VectorXi>;

// 用户声明在搜索球内的样本齐全。自动模式使用到已知最远样本的三维距离。
FT squared_range(const std::vector<P3>& sites, const P3& p, const Radii& radius, Eigen::Index i)
{
    FT furthest(0);
    for (const auto& s : sites) {
        const auto d=CGAL::squared_distance(p,s);
        if (d>furthest) furthest=d;
    }
    if (!radius.size()) return furthest;
    if (radius(i)<0.) throw std::invalid_argument("Surface search radius must be non-negative");
    const FT r(radius(i));
    const FT r2=r*r;
    if (r2<furthest) throw std::invalid_argument("Surface search radius does not contain all supplied samples");
    return r2;
}

// 两份 CGAL Reference 的共同合同：必须是有限截面，且 R 严格大于所有
// Voronoi 顶点到 p 的最大半径的两倍。不能只检查存在一个满足的三角面。
bool certifies_range(const RT& rt,RT::Vertex_handle v,const P3& p,const FT& radius2)
{
    if (v==RT::Vertex_handle() || v->is_hidden() || rt.dimension()!=2) return false;
    auto face=rt.incident_faces(v);
    if (face==RT::Face_circulator()) return false;
    const auto begin=face;
    do {
        if (rt.is_infinite(face) || !(FT(4)*CGAL::squared_distance(p,rt.dual(face))<radius2)) return false;
    } while (++face!=begin);
    return true;
}

CertificateResult surface_impl(Points samples,Points queries,Points normals,bool coordinates,const Radii* radius)
{
    check(samples,3);
    check(queries,3);
    check(normals,3);
    if (queries.rows()!=normals.rows() || samples.rows()<3)
        throw std::invalid_argument("Expected at least three samples and one normal per query");
    if (radius && (!radius->allFinite() || (radius->size() && radius->size()!=queries.rows())))
        throw std::invalid_argument("Expected finite search radii, one per query");
    std::vector<P3> sites;
    std::map<P3,int> ids;
    sites.reserve(samples.rows());
    for (Eigen::Index i=0;i<samples.rows();++i) {
        P3 p(samples(i,0),samples(i,1),samples(i,2));
        if (!ids.emplace(p,static_cast<int>(i)).second)
            throw std::invalid_argument("Surface samples must be distinct");
        sites.push_back(p);
    }
    CSR output(queries.rows());
    Eigen::VectorXi certificates=Eigen::VectorXi::Zero(radius?queries.rows():0);
    std::vector<std::pair<P3,FT>> found;
    for (Eigen::Index i=0;i<queries.rows();++i) {
        const P3 p(queries(i,0),queries(i,1),queries(i,2));
        const V3 n(normals(i,0),normals(i,1),normals(i,2));
        if (n==CGAL::NULL_VECTOR) throw std::invalid_argument("Surface normal must be nonzero");
        const FT radius2=radius?squared_range(sites,p,*radius,i):FT(0);
        found.clear();
        FT norm(0);
        const bool at_site=ids.contains(p);
        if (at_site) {
            found.emplace_back(p,FT(1));
            norm=FT(1);
        }
        if (!at_site || radius) {
            const Traits traits(p,n);
            RT rt(traits);
            const auto point_to_wp=traits.construct_weighted_point_2_object();
            const auto wp_to_point=traits.construct_point_2_object();
            for (const auto& s:sites) rt.insert(point_to_wp(s));
            if (rt.dimension()==2) {
                const auto q=point_to_wp(p);
                RT::Locate_type lt;
                int pos;
                const auto f=rt.locate(q,lt,pos);
                if (at_site && lt==RT::VERTEX) {
                    // 同址坐标仍是 Kronecker 值；同址并不等于整条 Voronoi 边界已证实齐全。
                    certificates(i)=certifies_range(rt,f->vertex(pos),p,radius2);
                } else if (!at_site) {
                    if (lt==RT::VERTEX)
                        throw std::invalid_argument("Surface query projects onto a sample at another height");
                    const bool bounded=lt==RT::FACE ||
                        (lt==RT::EDGE && !rt.is_infinite(f) && !rt.is_infinite(f->neighbor(pos)));
                    RT::Vertex_handle actual;
                    if (bounded && coordinates) {
                        // 区域和归一化继续使用原生面积坐标，与不请求证书时相同。
                        std::vector<std::pair<RT::Weighted_point,FT>> raw;
                        const auto status=CGAL::regular_neighbor_coordinates_2(rt,q,std::back_inserter(raw),f);
                        if (status.third) {
                            norm=status.second;
                            for (const auto& [point,w]:raw) found.emplace_back(wp_to_point(point),w);
                        }
                        if (radius && !found.empty()) actual=rt.insert(q,f);
                    } else if (bounded) {
                        // 原生无筛选邻居函数 6.2.1 的后置++会在首圈提前退出；
                        // 用同一 CGAL 剖分的完整一环，不通过坐标权重推断邻居。
                        actual=rt.insert(q,f);
                        if (actual!=RT::Vertex_handle() && !actual->is_hidden()) {
                            auto current=rt.incident_vertices(actual);
                            const auto begin=current;
                            do {
                                if (rt.is_infinite(current)) throw std::runtime_error("Surface neighborhood is unbounded");
                                found.emplace_back(wp_to_point(current->point()),FT(1));
                            } while (++current!=begin);
                            norm=FT(found.size());
                        }
                    }
                    if (radius && !found.empty()) certificates(i)=certifies_range(rt,actual,p,radius2);
                }
            }
        }
        std::vector<std::pair<int,FT>> entries;
        entries.reserve(found.size());
        for (const auto& [site,w]:found) entries.emplace_back(ids.at(site),w);
        output.append(i,entries,norm);
    }
    auto [offsets,indices,weights]=output.finish();
    if (!coordinates) weights.resize(0);
    return {std::move(offsets),std::move(indices),std::move(weights),std::move(certificates)};
}

SparseResult surface(Points samples,Points queries,Points normals,bool coordinates)
{
    auto [offsets,indices,weights,unused]=surface_impl(samples,queries,normals,coordinates,nullptr);
    return {std::move(offsets),std::move(indices),std::move(weights)};
}

CertificateResult surface_certified(Points samples,Points queries,Points normals,bool coordinates,const Radii& radius)
{
    return surface_impl(samples,queries,normals,coordinates,&radius);
}
}

NB_MODULE(_surface_neighbors_3,m)
{
    m.def("surface_neighbors",&surface,"samples"_a,"queries"_a,"normals"_a,"coordinates"_a,
          nb::call_guard<nb::gil_scoped_release>());
    m.def("surface_neighbors_certified",&surface_certified,
          "samples"_a,"queries"_a,"normals"_a,"coordinates"_a,"radius"_a,
          nb::call_guard<nb::gil_scoped_release>());
}
