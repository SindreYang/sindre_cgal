// 用有向主曲率及其导数追踪曲面脊线。
#include "checked_mesh_query.h"
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/Ridges.h>
#include <CGAL/Umbilics.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <memory>
#include <set>

namespace {
using mesh_query::Mesh;
using mesh_query::VRef;
using mesh_query::FRef;
using V = compas::RowMatrixXd;
using F = compas::RowMatrixXi;
using Vec = compas::Kernel::Vector_3;
using Ridge = CGAL::Ridge_line<Mesh>;
using Index = Eigen::Index;

// 即刻接管 CGAL 写入的裸指针。
struct RidgeList : std::vector<std::unique_ptr<Ridge>> {
    using value_type = Ridge*;
    void push_back(Ridge* ridge) { emplace_back(std::unique_ptr<Ridge>(ridge)); }
};

auto extract(VRef points, FRef faces, VRef k, VRef b, VRef d1, VRef d2, VRef p,
             int kind, bool fourth)
{
    const Index n = points.rows();
    if (kind < 0 || kind > 2 || k.cols() != 2 || b.cols() != 2 || p.cols() != 2
        || d1.cols() != 3 || d2.cols() != 3 || k.rows() != n || b.rows() != n
        || p.rows() != (fourth ? n : 0) || d1.rows() != n || d2.rows() != n
        || !k.allFinite() || !b.allFinite() || !p.allFinite() || !d1.allFinite() || !d2.allFinite())
        throw std::invalid_argument("Invalid ridge field dimensions or nonfinite values");
    for (Index i = 0; i < n; ++i) {
        if (k(i,0) < k(i,1)
            || std::abs(d1.row(i).squaredNorm() - 1) > 1e-6
            || std::abs(d2.row(i).squaredNorm() - 1) > 1e-6
            || std::abs(d1.row(i).dot(d2.row(i))) > 1e-6)
            throw std::invalid_argument("Expected k1 >= k2 and orthonormal principal directions");
    }
    auto mesh = mesh_query::make_query_mesh(points, faces);
    if (faces.rows() == 0)
        return std::make_tuple(V(0,3), Eigen::VectorXi::Zero(1).eval(), Eigen::VectorXi(0),
                               V(0,2), F(0,2), Eigen::VectorXd(0));

    std::vector<Mesh::Halfedge_index> nonmanifold;
    CGAL::Polygon_mesh_processing::non_manifold_vertices(mesh, std::back_inserter(nonmanifold));
    if (!nonmanifold.empty())
        throw std::invalid_argument("Ridges require manifold mesh vertices");

    // 上游只接受 0/2 次穿边；上游发行版对异常穿边可能继续使用无效半边。
    for (auto face : mesh.faces()) {
        const auto h = mesh.halfedge(face);
        const auto v0 = mesh.source(h).idx(), v1 = mesh.target(h).idx();
        const auto v2 = mesh.target(mesh.next(h)).idx();
        const std::array<int,3> v{static_cast<int>(v0), static_cast<int>(v1), static_cast<int>(v2)};
        const auto dot = [&](int a, int z) {
            return CGAL::scalar_product(Vec(d1(a,0), d1(a,1), d1(a,2)),
                                        Vec(d1(z,0), d1(z,1), d1(z,2)));
        };
        const std::array<double,3> cos{dot(v[0],v[1]),dot(v[1],v[2]),dot(v[2],v[0])};
        const auto coh = cos[0]*cos[2]*cos[1];
        if (coh < 0)
            continue;
        for (int axis = 0; axis < 2; ++axis) {
            if ((kind == 0 && axis != 0) || (kind == 1 && axis != 1))
                continue;
            int crossings = 0;
            for (int j = 0; j < 3; ++j) {
                const double a = b(v[j], axis), z = b(v[(j+1)%3], axis);
                const double sign = a && z ? (cos[j]*a)*z : cos[j]*(a ? a : z);
                const double reversed = a && z ? (cos[j]*z)*a : sign;
                if (!std::isfinite(sign) || !std::isfinite(reversed)
                    || !std::isfinite(std::abs(a) + std::abs(z)))
                    throw std::invalid_argument("Ridge derivatives overflow crossing arithmetic");
                if ((sign < 0) != (reversed < 0))
                    throw std::invalid_argument("Ridge crossing sign is not representable consistently");
                if (sign < 0) ++crossings;
            }
            if (crossings % 2 != 0 || (crossings && coh == 0))
                throw std::invalid_argument("Ambiguous ridge crossings; check direction and derivative fields");
        }
    }

    using ScalarMap = Mesh::Property_map<Mesh::Vertex_index, double>;
    using VectorMap = Mesh::Property_map<Mesh::Vertex_index, Vec>;
    auto k1 = mesh.add_property_map<Mesh::Vertex_index,double>("v:k1").first;
    auto k2 = mesh.add_property_map<Mesh::Vertex_index,double>("v:k2").first;
    auto b0 = mesh.add_property_map<Mesh::Vertex_index,double>("v:b0").first;
    auto b3 = mesh.add_property_map<Mesh::Vertex_index,double>("v:b3").first;
    auto p1 = mesh.add_property_map<Mesh::Vertex_index,double>("v:p1", 0.).first;
    auto p2 = mesh.add_property_map<Mesh::Vertex_index,double>("v:p2", 0.).first;
    auto a1 = mesh.add_property_map<Mesh::Vertex_index,Vec>("v:d1").first;
    auto a2 = mesh.add_property_map<Mesh::Vertex_index,Vec>("v:d2").first;
    for (auto v : mesh.vertices()) {
        const auto i = v.idx();
        k1[v] = k(i,0); k2[v] = k(i,1);
        b0[v] = b(i,0); b3[v] = b(i,1);
        a1[v] = Vec(d1(i,0), d1(i,1), d1(i,2));
        a2[v] = Vec(d2(i,0), d2(i,1), d2(i,2));
        if (fourth) {
            p1[v] = p(i,0); p2[v] = p(i,1);
        }
    }
    CGAL::Ridge_approximation<Mesh,ScalarMap,VectorMap> approx(mesh,k1,k2,b0,b3,a1,a2,p1,p2);
    RidgeList ridges;
    const auto order = fourth ? CGAL::Ridge_order_4 : CGAL::Ridge_order_3;
    if (kind == 0)
        approx.compute_max_ridges(std::back_inserter(ridges), order);
    else if (kind == 1)
        approx.compute_min_ridges(std::back_inserter(ridges), order);
    else
        approx.compute_crest_ridges(std::back_inserter(ridges), order);

    std::size_t count = 0;
    for (const auto& ridge : ridges)
        count += ridge->line()->size();
    if (count > static_cast<std::size_t>((std::numeric_limits<int>::max)()))
        throw std::overflow_error("Ridge points exceed the int32 index range");

    V xyz(count,3), metrics(ridges.size(),2);
    F edges(count,2);
    Eigen::VectorXd weights(count);
    Eigen::VectorXi offsets(ridges.size()+1), types(ridges.size());
    Index row = 0;
    offsets(0) = 0;
    for (std::size_t i = 0; i < ridges.size(); ++i) {
        const auto& ridge = *ridges[i];
        types(i) = static_cast<int>(ridge.line_type());
        metrics.row(i) << ridge.strength(), ridge.sharpness();
        for (const auto& [halfedge, w] : *ridge.line()) {
            const auto a = mesh.source(halfedge).idx(), z = mesh.target(halfedge).idx();
            if (a >= static_cast<std::size_t>(n) || z >= static_cast<std::size_t>(n)
                || !std::isfinite(w) || w < 0 || w > 1)
                throw std::runtime_error("CGAL returned an invalid ridge edge crossing");
            xyz.row(row) = w * points.row(a) + (1 - w) * points.row(z);
            edges.row(row) << a, z;
            weights(row++) = w;
        }
        offsets(i + 1) = static_cast<int>(row);
    }
    if (!xyz.allFinite() || !metrics.allFinite())
        throw std::runtime_error("CGAL returned nonfinite ridge data");
    return std::make_tuple(std::move(xyz), std::move(offsets), std::move(types),
                           std::move(metrics), std::move(edges), std::move(weights));
}

using Scalar_map = Mesh::Property_map<Mesh::Vertex_index,double>;
using Vector_map = Mesh::Property_map<Mesh::Vertex_index,Vec>;
using Native_umbilic = CGAL::Umbilic<Mesh>;
using Umbilic_base = CGAL::Umbilic_approximation<Mesh,Scalar_map,Vector_map>;

struct Checked_umbilics : Umbilic_base {
    using Umbilic_base::Umbilic_base;

    // Upstream compute() leaks rejected zero-index temporary objects, and its
    // patch explorer assumes the initial gate queue is nonempty. Keep the
    // original patch growth and index classification, guard those preconditions.
    std::vector<Native_umbilic> collect(double size)
    {
        std::vector<Native_umbilic> result;
        for (const auto v:P.vertices()) {
            if (P.halfedge(v)==Mesh::null_halfedge() || P.is_border(v)) continue;
            std::vector<Mesh::Vertex_index> neighborhood;
            std::list<Mesh::Halfedge_index> contour;
            double one_ring=0.;
            poly_neighbors->compute_one_ring(v,neighborhood,contour,one_ring);
            if (!(one_ring>0.) || !std::isfinite(one_ring*size)
                || std::none_of(contour.begin(),contour.end(),[&](auto h){return !P.is_border(h);}))
                continue;
            neighborhood.clear();
            contour.clear();
            poly_neighbors->compute_neighbors(v,neighborhood,contour,size);
            if (contour.size()<3 || neighborhood.empty()) continue;
            std::set<Mesh::Vertex_index> used;
            auto prev=contour.back();
            bool closed=true;
            for (const auto h:contour) {
                if (P.is_border(h) || P.source(h)!=P.target(prev) || !used.insert(P.target(h)).second) {
                    closed=false;
                    break;
                }
                prev=h;
            }
            if (!closed) continue;
            const double value=std::abs(get(k1,v)-get(k2,v));
            if (std::any_of(neighborhood.begin(),neighborhood.end(),[&](auto p) {
                return std::abs(get(k1,p)-get(k2,p))<value;
            })) continue;
            Native_umbilic candidate(P,v,contour);
            if (compute_type(candidate)!=0)
                result.push_back(std::move(candidate));
        }
        return result;
    }
};

auto extract_umbilics(VRef points,FRef faces,VRef curvatures,VRef d1,VRef d2,double patch_size)
{
    const auto n=points.rows();
    if (!std::isfinite(patch_size) || patch_size<1. || patch_size>64. || n>1000000
        || points.cols()!=3 || (points.size() && points.cwiseAbs().maxCoeff()>1e100)
        || curvatures.cols()!=2 || curvatures.rows()!=n || d1.cols()!=3 || d2.cols()!=3
        || d1.rows()!=n || d2.rows()!=n || !curvatures.allFinite() || !d1.allFinite() || !d2.allFinite())
        throw std::invalid_argument("Invalid umbilic field shape or patch-size bounds");
    for (Index i=0;i<n;++i) {
        if (curvatures(i,0)<curvatures(i,1) || !std::isfinite(curvatures(i,0)-curvatures(i,1))
            || std::abs(d1.row(i).squaredNorm()-1.)>1e-6 || std::abs(d2.row(i).squaredNorm()-1.)>1e-6
            || std::abs(d1.row(i).dot(d2.row(i)))>1e-6)
            throw std::invalid_argument("Expected k1 >= k2 and orthonormal principal directions");
    }
    auto mesh=mesh_query::make_query_mesh(points,faces);
    if (!mesh.number_of_faces())
        return std::make_tuple(Eigen::VectorXi(0),V(0,3),Eigen::VectorXi(0),Eigen::VectorXi::Zero(1).eval(),F(0,2));
    std::vector<Mesh::Halfedge_index> nonmanifold;
    CGAL::Polygon_mesh_processing::non_manifold_vertices(mesh,std::back_inserter(nonmanifold));
    if (!nonmanifold.empty()) throw std::invalid_argument("Umbilics require manifold mesh vertices");
    auto k1=mesh.add_property_map<Mesh::Vertex_index,double>("v:umb_k1").first;
    auto k2=mesh.add_property_map<Mesh::Vertex_index,double>("v:umb_k2").first;
    auto a=mesh.add_property_map<Mesh::Vertex_index,Vec>("v:umb_d1").first;
    auto b=mesh.add_property_map<Mesh::Vertex_index,Vec>("v:umb_d2").first;
    for (const auto v:mesh.vertices()) {
        const auto i=v.idx();
        k1[v]=curvatures(i,0);
        k2[v]=curvatures(i,1);
        a[v]=Vec(d1(i,0),d1(i,1),d1(i,2));
        b[v]=Vec(d2(i,0),d2(i,1),d2(i,2));
    }

    Checked_umbilics approximation(mesh,k1,k2,a,b);
    const auto parts=approximation.collect(patch_size);
    const auto limit=std::size_t((std::numeric_limits<int>::max)());
    std::size_t size=0;
    for (const auto& u:parts) {
        if (u.contour_list().size()>limit-size)
            throw std::overflow_error("Umbilic contour indices exceed int32 range");
        size+=u.contour_list().size();
    }
    Eigen::VectorXi ids(parts.size()), types(parts.size()), offsets(parts.size()+1);
    V positions(parts.size(),3);
    F ring_edges(size,2);
    Index cursor=0;
    offsets(0)=0;
    for (std::size_t i=0;i<parts.size();++i) {
        const auto& u=parts[i];
        ids(i)=int(u.vertex().idx());
        positions.row(i)=points.row(ids(i));
        types(i)=int(u.umbilic_type());
        for (const auto edge:u.contour_list())
            ring_edges.row(cursor++)<<int(mesh.source(edge).idx()),int(mesh.target(edge).idx());
        offsets(i+1)=int(cursor);
    }
    return std::make_tuple(std::move(ids),std::move(positions),std::move(types),
                           std::move(offsets),std::move(ring_edges));
}
}

NB_MODULE(_surface_ridges,m)
{
    m.def("extract", &extract, nb::call_guard<nb::gil_scoped_release>());
    m.def("extract_umbilics", &extract_umbilics, nb::call_guard<nb::gil_scoped_release>());
}
