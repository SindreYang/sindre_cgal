// 闭壳约束检查及返回的 float64 凸体检查。
#include "convex_decomposition_contract.h"
#include "checked_mesh_query.h"
#include <CGAL/Polygon_mesh_processing/connected_components.h>
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/Polygon_mesh_processing/orientation.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <array>
#include <cmath>
#include <iterator>
#include <set>
#include <utility>

namespace convex_decomposition {
namespace {
namespace PMP = CGAL::Polygon_mesh_processing;
using Mesh = mesh_query::Mesh;

Mesh checked_shell(VRef points,FRef faces)
{
    if (points.rows()<4 || faces.rows()<4 || points.cols()!=3 || !points.allFinite())
        throw std::invalid_argument("Expected a nonempty closed triangular shell");
    std::set<std::array<double,3>> unique;
    for (Eigen::Index i=0;i<points.rows();++i)
        if (!unique.emplace(std::array<double,3>{points(i,0),points(i,1),points(i,2)}).second)
            throw std::invalid_argument("Shell vertices must be geometrically distinct");
    auto mesh=mesh_query::make_query_mesh(points,faces);
    if (!CGAL::is_closed(mesh))
        throw std::invalid_argument("Shell must be closed");
    for (auto v : mesh.vertices())
        if (mesh.halfedge(v)==Mesh::null_halfedge())
            throw std::invalid_argument("Shell vertices must not be isolated");
    std::vector<Mesh::Halfedge_index> nonmanifold;
    PMP::non_manifold_vertices(mesh,std::back_inserter(nonmanifold));
    if (!nonmanifold.empty())
        throw std::invalid_argument("Shell must be manifold");
    auto components=mesh.add_property_map<Mesh::Face_index,std::size_t>("f:components").first;
    if (PMP::connected_components(mesh,components)!=1)
        throw std::invalid_argument("Expected one connected shell surface");
    if (PMP::does_self_intersect(mesh))
        throw std::invalid_argument("Shell must not self-intersect");
    return mesh;
}

void check_shell(VRef points,FRef faces)
{
    if (!PMP::is_outward_oriented(checked_shell(points,faces)))
        throw std::invalid_argument("Shell triangles must be outward oriented");
}

long double scaled_six_volume(VRef points, FRef faces, const Eigen::Vector3d& center,
                              Eigen::Ref<const Eigen::Vector3d> scale)
{
    // 与原输入在同一坐标原点和轴尺度比较，避免体积上溢或下溢。
    using Vector = Eigen::Matrix<long double,3,1>;
    const auto p = [&](int i) -> Vector {
        return ((points.row(i).transpose().cast<long double>()-center.cast<long double>()).array()
                /scale.cast<long double>().array()).matrix();
    };
    long double volume=0, correction=0;
    for (Eigen::Index i=0;i<faces.rows();++i) {
        const Vector a=p(faces(i,0)), b=p(faces(i,1)), c=p(faces(i,2));
        const long double step=a.dot(b.cross(c))-correction;
        const long double next=volume+step;
        correction=(next-volume)-step;
        volume=next;
    }
    return volume;
}

void check_rounded_convexity(VRef points, FRef faces, const Eigen::Vector3d& center,
                             const Eigen::Vector3d& scale)
{
    // 使用共同的轴尺度检查舍入后的支撑面；微小非共面允许到归一化长度 1e-9。
    V local=points.rowwise()-center.transpose();
    local.array().rowwise()/=scale.transpose().array();
    for (Eigen::Index i=0;i<faces.rows();++i) {
        const Eigen::Vector3d a=local.row(faces(i,0)), b=local.row(faces(i,1)),
                              c=local.row(faces(i,2));
        const Eigen::Vector3d normal=(b-a).cross(c-a);
        const double length=normal.stableNorm();
        if (!(length>0) || !std::isfinite(length))
            throw std::runtime_error("Rounded convex piece has an unstable support plane");
        const auto distances=(local.rowwise()-a.transpose())*(normal/length);
        if (!distances.allFinite() || distances.maxCoeff()>1e-9)
            throw std::runtime_error("Rounded convex piece failed support-plane checks");
    }
}
}

void check_input(VRef points, FRef faces)
{
    check_shell(points,faces);
}

void orient_approximate_output(VRef points,F& faces)
{
    // Only normalize a valid connected native shell. Input still goes through the strict check.
    auto mesh=checked_shell(points,faces);
    if (PMP::is_outward_oriented(mesh))
        return;
    PMP::reverse_face_orientations(mesh);
    if (!PMP::is_outward_oriented(mesh))
        throw std::invalid_argument("Native approximate shell cannot be oriented outward");
    for (Eigen::Index i=0;i<faces.rows();++i)
        std::swap(faces(i,1),faces(i,2));
}

void check_output(VRef points,FRef faces,const std::vector<Piece>& pieces)
{
    const Eigen::Vector3d center=points.row(0);
    const Eigen::Vector3d scale=points.colwise().maxCoeff()-points.colwise().minCoeff();
    if (!scale.allFinite() || (scale.array()<=0.).any())
        throw std::invalid_argument("Shell bounding-box dimensions exceed usable float64 range");
    const long double expected=scaled_six_volume(points,faces,center,scale);
    long double total=0;
    for (const auto& [v,f] : pieces) {
        try {
            check_shell(v,f);
        } catch (const std::invalid_argument& error) {
            throw std::runtime_error(std::string("Exact convex piece cannot be represented in float64: ")+error.what());
        }
        check_rounded_convexity(v,f,center,scale);
        const long double part=scaled_six_volume(v,f,center,scale);
        if (!std::isfinite(part) || part<=0.L)
            throw std::runtime_error("Rounded convex piece has unusable volume");
        total+=part;
    }
    if (!std::isfinite(expected) || expected<=0.L || !std::isfinite(total)
        || std::abs(total-expected)>1e-9L*expected)
        throw std::runtime_error("Rounded convex pieces failed volume conservation");
}
}
