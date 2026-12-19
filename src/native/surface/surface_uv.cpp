// 三角曲面数值展平；保留原始顶点索引和面连接。
#include "surface_uv_extra.h"
#include <CGAL/Polygon_2_algorithms.h>
#include <CGAL/Polygon_mesh_processing/border.h>
#include <CGAL/Polygon_mesh_processing/connected_components.h>
#include <CGAL/Surface_mesh_parameterization/Barycentric_mapping_parameterizer_3.h>
#include <CGAL/Surface_mesh_parameterization/Discrete_authalic_parameterizer_3.h>
#include <CGAL/Surface_mesh_parameterization/Discrete_conformal_map_parameterizer_3.h>
#include <CGAL/Surface_mesh_parameterization/LSCM_parameterizer_3.h>
#include <CGAL/Surface_mesh_parameterization/Mean_value_coordinates_parameterizer_3.h>
#include <CGAL/Surface_mesh_parameterization/parameterize.h>
#include <cmath>
#include <iterator>
#include <limits>
#include <nanobind/stl/array.h>
#include <set>

namespace {
using namespace mesh_query;
using Point2 = compas::Kernel::Point_2;
namespace PMP = CGAL::Polygon_mesh_processing;
namespace SMP = CGAL::Surface_mesh_parameterization;

compas::RowMatrixXd parameterize_default(VRef vertices, FRef faces, const std::string& method, double arap_lambda)
{
    if (method == "arap" && (!std::isfinite(arap_lambda) || arap_lambda < 0.)) {
        throw std::invalid_argument("arap_lambda must be finite and non-negative");
    }
    if (method != "arap" && arap_lambda != 1000.) {
        throw std::invalid_argument("arap_lambda is only available for the arap method");
    }
    auto mesh = make_query_mesh(vertices, faces);
    if (mesh.number_of_faces() == 0) throw std::invalid_argument("Expected a nonempty triangulated disk");
    for (auto v : mesh.vertices()) {
        if (mesh.is_isolated(v)) throw std::invalid_argument("A disk mesh cannot have isolated vertices");
    }
    auto component = mesh.add_property_map<Mesh::Face_index, std::size_t>("f:uv_component", 0).first;
    std::vector<Mesh::Halfedge_index> borders;
    CGAL::extract_boundary_cycles(mesh, std::back_inserter(borders));
    const auto chi = static_cast<Eigen::Index>(mesh.number_of_vertices())
        - static_cast<Eigen::Index>(mesh.number_of_edges()) + static_cast<Eigen::Index>(mesh.number_of_faces());
    if (PMP::connected_components(mesh, component) != 1 || borders.size() != 1 || chi != 1) {
        throw std::invalid_argument("Expected one connected disk with a single boundary; cut the mesh first");
    }
    const auto nan = std::numeric_limits<double>::quiet_NaN();
    auto uv = mesh.add_property_map<Mesh::Vertex_index, Point2>("v:query_uv", Point2(nan, nan)).first;
    const auto border = borders.front();
    SMP::Error_code status;
    if (method == "mean_value") {
        status = SMP::parameterize(mesh, SMP::Mean_value_coordinates_parameterizer_3<Mesh>{}, border, uv);
    } else if (method == "tutte") {
        status = SMP::parameterize(mesh, SMP::Barycentric_mapping_parameterizer_3<Mesh>{}, border, uv);
    } else if (method == "authalic") {
        status = SMP::parameterize(mesh, SMP::Discrete_authalic_parameterizer_3<Mesh>{}, border, uv);
    } else if (method == "conformal") {
        status = SMP::parameterize(mesh, SMP::Discrete_conformal_map_parameterizer_3<Mesh>{}, border, uv);
    } else if (method == "lscm") {
        status = SMP::parameterize(mesh, SMP::LSCM_parameterizer_3<Mesh>{}, border, uv);
    } else if (method == "arap") {
        status = surface_uv::arap(mesh,border,uv,arap_lambda);
    } else {
        throw std::invalid_argument("Unsupported parameterization method");
    }
    if (status != SMP::OK) {
        throw std::runtime_error(std::string("CGAL parameterization failed: ") + SMP::get_error_message(status));
    }

    compas::RowMatrixXd result(vertices.rows(), 2);
    for (auto v : mesh.vertices()) result.row(v.idx()) << uv[v].x(), uv[v].y();
    if (!result.allFinite()) throw std::runtime_error("Missing or non-finite UV coordinates");
    // 允许整个坐标系镜像，但禁止局部方向不一致或退化面。
    auto sign = CGAL::COLLINEAR;
    for (Eigen::Index i = 0; i < faces.rows(); ++i) {
        const auto point = [&](int j) { return Point2(result(faces(i,j), 0), result(faces(i,j), 1)); };
        const auto orientation = CGAL::orientation(point(0), point(1), point(2));
        if (orientation == CGAL::COLLINEAR || (sign != CGAL::COLLINEAR && orientation != sign)) {
            throw std::runtime_error("Parameterization contains a flipped or degenerate face");
        }
        sign = orientation;
    }
    if (sign == CGAL::CLOCKWISE) result.col(1) *= -1.0;

    // 圆盘三角面同向且边界是简单环，排除自由边界发生跨越或自接触。
    if (method == "arap") {
        std::vector<Point2> outline;
        for (const auto h:CGAL::halfedges_around_face(border,mesh)) {
            const auto i=mesh.source(h).idx();
            outline.emplace_back(result(i,0),result(i,1));
        }
        if (!CGAL::is_simple_2(outline.begin(),outline.end(),compas::Kernel{}))
            throw std::runtime_error("ARAP parameterization contains a self-intersecting boundary");
    }
    return result;
}
// 非默认模式才进入新参数面；默认公开输出保持此前的原生路径。
compas::RowMatrixXd parameterize(
    VRef v,FRef f,const std::string& method,double lambda,const std::string& boundary,
    const surface_uv::Corners& corners,const surface_uv::Anchor& anchors,
    unsigned iterations,double tolerance,const surface_uv::Anchor& outer_boundary_edge)
{
    using namespace surface_uv;
    const bool has_outer=outer_boundary_edge!=Anchor{-1,-1};
    const bool has_anchors=anchors!=Anchor{-1,-1};
    const bool has_corners=corners!=Corners{-1,-1,-1,-1};
    const bool custom_arap=iterations!=50 || tolerance!=1e-6;
    if (!has_outer && !has_anchors && !has_corners && !custom_arap && boundary=="circle_arc_length")
        return parameterize_default(v,f,method,lambda);
    if (!std::isfinite(lambda) || lambda<0. || !std::isfinite(tolerance) || tolerance<0.
        || iterations<1 || iterations>std::numeric_limits<int>::max())
        throw std::invalid_argument("Invalid ARAP lambda, iteration limit or tolerance");
    if (method!="arap" && (lambda!=1000. || custom_arap))
        throw std::invalid_argument("ARAP settings are only available for the arap method");
    if (has_outer && method!="tutte")
        throw std::invalid_argument("More than one boundary is supported only for the Tutte chart");
    if (has_anchors && method!="lscm" && !(method=="arap" && lambda==0.))
        throw std::invalid_argument("Explicit anchors require lscm or arap with lambda zero");
    if ((method=="arap" || method=="lscm") && (has_corners || boundary!="circle_arc_length"))
        throw std::invalid_argument("Free-boundary methods do not use a fixed boundary");

    auto [mesh,border]=has_outer ? checked_holed_chart(v,f,outer_boundary_edge) : checked_disk(v,f);
    require_finite_edge_area(mesh,method=="arap" ? "ARAP" : "UV parameterization");
    if (has_anchors && (anchors[0]<0 || anchors[1]<0 || anchors[0]>=v.rows()
                        || anchors[1]>=v.rows() || anchors[0]==anchors[1]))
        throw std::invalid_argument("Explicit anchors require two distinct original vertices");
    auto uv=empty_uv_map(mesh);
    SMP::Error_code status;
    if (method=="arap") {
        status=surface_uv::arap(mesh,border,uv,lambda,anchors,iterations,tolerance);
    } else if (method=="lscm") {
        using Lscm=SMP::LSCM_parameterizer_3<Mesh>;
        const Lscm::Border_parameterizer pins{Vertex(anchors[0]),Vertex(anchors[1])};
        status=SMP::parameterize(mesh,Lscm{pins},border,uv);
    } else {
        status=fixed_uv(mesh,border,uv,method,boundary,corners);
    }
    if (status!=SMP::OK)
        throw std::runtime_error(std::string("CGAL parameterization failed: ")+SMP::get_error_message(status));

    auto mapped=read_uv(mesh,uv);
    const auto chirality=exact_uv_orientation(f,mapped);
    if (chirality==CGAL::COLLINEAR || !simple_outline(mesh,border,mapped) || !native_injective(mesh,border,uv))
        throw std::runtime_error("Parameterization contains an overlapping, flipped or degenerate face");

    if (has_outer) {
        // 显式外环应包住所有保留内孔，任何孔重叠或接触都不能视为成功。
        std::vector<Point2> outer;
        std::set<Halfedge> outer_edges;
        for (auto h:CGAL::halfedges_around_face(border,mesh)) {
            outer.push_back(uv[mesh.source(h)]);
            outer_edges.insert(h);
        }
        std::vector<Halfedge> loops;
        CGAL::extract_boundary_cycles(mesh,std::back_inserter(loops));
        for (auto h:loops) if (!outer_edges.count(h)) {
            if (!simple_outline(mesh,h,mapped))
                throw std::runtime_error("Parameterization contains a nonsimple inner boundary");
            for (auto hh:CGAL::halfedges_around_face(h,mesh)) {
                if (CGAL::bounded_side_2(outer.begin(),outer.end(),uv[mesh.source(hh)],compas::Kernel{})!=CGAL::ON_BOUNDED_SIDE)
                    throw std::runtime_error("The selected outer UV boundary does not enclose every hole");
            }
        }
    }
    if (chirality==CGAL::CLOCKWISE) {
        if (method=="lscm" && has_anchors) mapped.col(1).array()=1.-mapped.col(1).array();
        else mapped.col(1)*=-1.;
    }
    return mapped;
}
} // namespace

NB_MODULE(_surface_uv, m)
{
    using namespace surface_uv;
    m.def("parameterize",&parameterize,"vertices"_a,"faces"_a,"method"_a,"arap_lambda"_a=1000.,
          "boundary"_a="circle_arc_length","corners"_a=Corners{-1,-1,-1,-1},
          "anchors"_a=Anchor{-1,-1},"arap_iterations"_a=50U,"arap_tolerance"_a=1e-6,
          "outer_boundary_edge"_a=Anchor{-1,-1});
    bind_uv_seams(m);
    bind_uv_orbifold(m);
    bind_uv_iterative_authalic(m);
    bind_uv_diagnostics(m);
}
