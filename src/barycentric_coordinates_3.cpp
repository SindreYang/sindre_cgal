// 四面体及三角多面体笼上的三维重心坐标。
#include "checked_mesh_query.h"
#include <CGAL/Barycentric_coordinates_3/Discrete_harmonic_coordinates_3.h>
#include <CGAL/Barycentric_coordinates_3/boundary_coordinates_3.h>
#include <CGAL/Barycentric_coordinates_3/Mean_value_coordinates_3.h>
#include <CGAL/Barycentric_coordinates_3/Wachspress_coordinates_3.h>
#include <CGAL/Barycentric_coordinates_3/tetrahedron_coordinates_3.h>
#include <CGAL/Barycentric_coordinates_2/triangle_coordinates_2.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Polygon_mesh_processing/connected_components.h>
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/Polygon_mesh_processing/orientation.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <CGAL/Side_of_triangle_mesh.h>
#include <CGAL/convexity_check_3.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <optional>
#include <set>
#include <string>
#include <type_traits>
#include <vector>

namespace {
namespace BC = CGAL::Barycentric_coordinates;
namespace PMP = CGAL::Polygon_mesh_processing;
using namespace mesh_query;
using E = CGAL::Exact_predicates_exact_constructions_kernel;
using K = compas::Kernel;
using M = compas::RowMatrixXd;
using Index = Eigen::Index;
using Face = Mesh::Face_index;

template<class Point>
Point point(VRef xyz, Index i)
{
    return Point(xyz(i,0), xyz(i,1), xyz(i,2));
}

M tetrahedron(VRef vertices, VRef queries)
{
    if (vertices.rows()!=4 || vertices.cols()!=3 || queries.cols()!=3
        || !vertices.allFinite() || !queries.allFinite())
        throw std::invalid_argument("Expected a finite (4,3) tetrahedron and (Q,3) queries");
    const auto a=point<E::Point_3>(vertices,0), b=point<E::Point_3>(vertices,1),
               c=point<E::Point_3>(vertices,2), d=point<E::Point_3>(vertices,3);
    if (CGAL::orientation(a,b,c,d) == CGAL::COPLANAR)
        throw std::invalid_argument("Tetrahedron has zero volume");
    M result(queries.rows(),4);
    for (Index i=0; i<queries.rows(); ++i) {
        const auto w=BC::tetrahedron_coordinates_3(a,b,c,d,point<E::Point_3>(queries,i));
        for (int j=0; j<4; ++j) result(i,j)=CGAL::to_double(CGAL::exact(w[j]));
    }
    if (!result.allFinite())
        throw std::overflow_error("Exact tetrahedral weights exceed float64 range");
    return result;
}

Mesh check_cage(VRef vertices, FRef faces, bool convex)
{
    if (vertices.rows()<4 || faces.rows()<4 || vertices.cols()!=3 || !vertices.allFinite())
        throw std::invalid_argument("Cage must be a nonempty closed triangular polyhedron");
    std::set<std::array<double,3>> unique;
    for (Index i=0; i<vertices.rows(); ++i) {
        if (!unique.insert({vertices(i,0),vertices(i,1),vertices(i,2)}).second)
            throw std::invalid_argument("Cage vertices must be geometrically distinct");
    }
    auto mesh=make_query_mesh(vertices,faces);
    if (!CGAL::is_closed(mesh))
        throw std::invalid_argument("Cage must be closed");
    for (auto v : mesh.vertices())
        if (mesh.halfedge(v)==Mesh::null_halfedge())
            throw std::invalid_argument("Cage vertices must not be isolated");
    std::vector<Mesh::Halfedge_index> nonmanifold;
    PMP::non_manifold_vertices(mesh,std::back_inserter(nonmanifold));
    if (!nonmanifold.empty())
        throw std::invalid_argument("Cage must be manifold");
    auto components=mesh.add_property_map<Face,std::size_t>("f:components").first;
    if (PMP::connected_components(mesh,components)!=1)
        throw std::invalid_argument("Cage must have one connected surface");
    mesh.remove_property_map(components);
    if (PMP::does_self_intersect(mesh))
        throw std::invalid_argument("Cage must not self-intersect");
    if (!PMP::is_outward_oriented(mesh))
        throw std::invalid_argument("Cage triangles must be outward oriented");
    if (convex && !CGAL::is_strongly_convex_3(mesh))
        throw std::invalid_argument("Wachspress and discrete harmonic require a convex cage");
    return mesh;
}

std::array<Mesh::Vertex_index,3> corners(const Mesh& mesh, Face face)
{
    const auto h=mesh.halfedge(face);
    return {mesh.source(h),mesh.target(h),mesh.target(mesh.next(h))};
}

template<class Row>
void boundary_row(const Mesh& mesh, VRef vertices, const K::Point_3& q,
                  const E::Point_3& exact_q, Row row)
{
    // 上游的边界分类比较与无限支撑平面的距离，不判三角形范围。
    // 这里改为精确查找包含查询的实际三角形，且在该三角形上求坐标。
    for (auto f : mesh.faces()) {
        const auto ids=corners(mesh,f);
        if (!K::Triangle_3(mesh.point(ids[0]),mesh.point(ids[1]),mesh.point(ids[2])).has_on(q))
            continue;
        const auto a=point<E::Point_3>(vertices,ids[0].idx()), b=point<E::Point_3>(vertices,ids[1].idx()),
                   c=point<E::Point_3>(vertices,ids[2].idx());
        const E::Plane_3 plane(a,b,c);
        std::array<E::FT,3> w;
        BC::triangle_coordinates_2(plane.to_2d(a),plane.to_2d(b),plane.to_2d(c),
                                   plane.to_2d(exact_q),w.begin());
        row.setZero();
        for (int j=0;j<3;++j)
            row(ids[j].idx())=CGAL::to_double(CGAL::exact(w[j]));
        return;
    }
    throw std::runtime_error("Boundary classification did not yield a containing triangle");
}

// 原生 edge 策略选择第一张足够近的支撑平面。仅允许它落在有限面上，
// 预判和导出检验均不把无限延长部分当作三角面。
std::optional<std::array<double,3>> projection(const Mesh& mesh,VRef vertices,
                                               const K::Point_3& q,const E::Point_3& eq,
                                               bool permit)
{
    const auto tolerance=BC::internal::get_tolerance<double>();
    for (auto f:mesh.faces()) {
        const auto vv=corners(mesh,f);
        const auto& a=mesh.point(vv[0]);const auto& b=mesh.point(vv[1]);const auto& c=mesh.point(vv[2]);
        const auto n=CGAL::cross_product(b-a,c-a);
        const double length=std::sqrt(n.squared_length());
        if (!(length>0) || !std::isfinite(length))
            throw std::runtime_error("Cage face normal is not representable");
        if (!(std::abs((a-q)*(n/length))<tolerance)) continue;
        if (!permit) throw std::invalid_argument("Exterior cage query approaches a face supporting plane");
        const auto ea=point<E::Point_3>(vertices,vv[0].idx()),eb=point<E::Point_3>(vertices,vv[1].idx()),
                   ec=point<E::Point_3>(vertices,vv[2].idx());
        const auto foot=E::Plane_3(ea,eb,ec).projection(eq);
        if (!E::Triangle_3(ea,eb,ec).has_on(foot))
            throw std::invalid_argument("Cage query approaches a face plane outside the actual triangle");
        return std::array<double,3>{{CGAL::to_double(foot.x()),CGAL::to_double(foot.y()),CGAL::to_double(foot.z())}};
    }
    return std::nullopt;
}

template<class Row>
void check_row(const Row& row,VRef vertices,const std::array<double,3>& expected,Index i,double scale)
{
    if (!row.allFinite())
        throw std::runtime_error("CGAL returned nonfinite cage weights at query row "+std::to_string(i));
    const double total=row.sum(), magnitude=row.cwiseAbs().sum();
    if (!std::isfinite(magnitude) || magnitude>1e6 || std::abs(total-1)>1e-9)
        throw std::runtime_error("Cage weights are numerically unstable at query row "+std::to_string(i));
    for (int axis=0; axis<3; ++axis) {
        // 检查重建的实际浮点坐标；先比较归一化的相对差值。
        const auto delta=((vertices.col(axis).array()-expected[axis])/scale).matrix();
        const double error=std::abs(row.dot(delta));
        if (!std::isfinite(error) || error>1e-8)
            throw std::runtime_error("Cage weights failed affine precision at query row "+std::to_string(i));
    }
}

template<class Algorithm>
M evaluate(const Mesh& mesh,VRef vertices,VRef queries,bool use_edge,bool extrapolate)
{
    CGAL::Side_of_triangle_mesh<Mesh,K> side(mesh);
    Algorithm compute(mesh,use_edge ? BC::Computation_policy_3::FAST_WITH_EDGE_CASES
                                    : BC::Computation_policy_3::FAST);
    const double scale=(vertices.colwise().maxCoeff()-vertices.colwise().minCoeff()).maxCoeff();
    if (!std::isfinite(scale) || !(scale>0))
        throw std::invalid_argument("Cage scale must be representable in float64");
    M result(queries.rows(),vertices.rows());
    for (Index i=0;i<queries.rows();++i) {
        const auto q=point<K::Point_3>(queries,i);
        const auto where=side(q);
        if (where==CGAL::ON_UNBOUNDED_SIDE && !extrapolate) {
            result.row(i).setConstant(std::numeric_limits<double>::quiet_NaN());
            continue;
        }
        std::array<double,3> expected{{q.x(),q.y(),q.z()}};
        const auto eq=point<E::Point_3>(queries,i);
        if (where==CGAL::ON_BOUNDARY) {
            boundary_row(mesh,vertices,q,eq,result.row(i));
        } else {
            bool native_projection=false;
            if (where==CGAL::ON_UNBOUNDED_SIDE) {
                static_cast<void>(projection(mesh,vertices,q,eq,false));
            } else if (use_edge) {
                if (const auto foot=projection(mesh,vertices,q,eq,true)) {
                    expected=*foot;
                    native_projection=true;
                }
            }
            if constexpr (std::is_same_v<Algorithm,BC::Mean_value_coordinates_3<Mesh>>) {
                if (!native_projection) for (auto f:mesh.faces()) {
                    const auto ids=corners(mesh,f);
                    if (CGAL::coplanar(mesh.point(ids[0]),mesh.point(ids[1]),mesh.point(ids[2]),q))
                        throw std::runtime_error("Mean value interior query lies on an extended face plane at row "
                                                 +std::to_string(i));
                }
            }
            compute(q,result.data()+i*result.cols());
        }
        check_row(result.row(i),vertices,expected,i,scale);
    }
    return result;
}

M polyhedron(VRef vertices,FRef faces,VRef queries,int method,bool use_edge,bool extrapolate)
{
    if (queries.cols()!=3 || !queries.allFinite() || method<0 || method>2)
        throw std::invalid_argument("Expected finite (Q,3) queries and a supported method");
    const auto mesh=check_cage(vertices,faces,method!=0);
    if (method==0)
        return evaluate<BC::Mean_value_coordinates_3<Mesh>>(mesh,vertices,queries,use_edge,extrapolate);
    if (method==1)
        return evaluate<BC::Discrete_harmonic_coordinates_3<Mesh>>(mesh,vertices,queries,use_edge,extrapolate);
    return evaluate<BC::Wachspress_coordinates_3<Mesh>>(mesh,vertices,queries,use_edge,extrapolate);
}

auto boundary(VRef vertices,FRef faces,VRef queries)
{
    if (queries.cols()!=3 || !queries.allFinite())
        throw std::invalid_argument("Expected finite (Q,3) boundary queries");
    const auto mesh=check_cage(vertices,faces,true);
    CGAL::Side_of_triangle_mesh<Mesh,K> side(mesh);
    Eigen::VectorXi where(queries.rows());
    M result(queries.rows(),vertices.rows());
    const double scale=(vertices.colwise().maxCoeff()-vertices.colwise().minCoeff()).maxCoeff();
    if (!(scale>0) || !std::isfinite(scale))
        throw std::invalid_argument("Cage scale must be representable in float64");
    for (Index i=0;i<queries.rows();++i) {
        const auto q=point<K::Point_3>(queries,i);
        const auto s=side(q);
        where[i]=s==CGAL::ON_BOUNDARY ? 0 : s==CGAL::ON_BOUNDED_SIDE ? 1 : -1;
        if (where[i]!=0) {
            result.row(i).setConstant(std::numeric_limits<double>::quiet_NaN());
            continue;
        }
        const auto eq=point<E::Point_3>(queries,i);
        static_cast<void>(projection(mesh,vertices,q,eq,true));
        const auto status=BC::boundary_coordinates_3(mesh,q,result.data()+i*result.cols());
        if (!status.second)
            throw std::runtime_error("CGAL did not recognize the actual convex cage boundary");
        check_row(result.row(i),vertices,{{q.x(),q.y(),q.z()}},i,scale);
    }
    return std::make_tuple(std::move(where),std::move(result));
}

}

NB_MODULE(_barycentric_coordinates_3,m)
{
    m.def("tetrahedron",&tetrahedron,nb::call_guard<nb::gil_scoped_release>());
    m.def("polyhedron",&polyhedron,"vertices"_a,"faces"_a,"queries"_a,"method"_a,"use_edge"_a=false,
          "extrapolate"_a=false,nb::call_guard<nb::gil_scoped_release>());
    m.def("boundary",&boundary,"vertices"_a,"faces"_a,"queries"_a,nb::call_guard<nb::gil_scoped_release>());
}
