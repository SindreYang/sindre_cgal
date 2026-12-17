// CGAL 形状直径与曲面分割；输出逐面保留原输入顺序。
#include "checked_mesh_query.h"
#include <CGAL/boost/graph/helpers.h>
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/mesh_segmentation.h>
#include <cmath>
#include <iterator>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <unordered_set>

namespace {
using namespace mesh_query;

using Diameters = std::tuple<compas::RowMatrixXd,double,double>;
using Sdf_map = Mesh::Property_map<Mesh::Face_index,double>;
namespace PMP = CGAL::Polygon_mesh_processing;

Mesh checked_sdf_mesh(VRef v,FRef f,bool advanced)
{
    if (f.rows()>(std::numeric_limits<int>::max)()/3)
        throw std::invalid_argument("Shape diameter mesh exceeds the int32 capacity");
    auto mesh=make_query_mesh(v,f);
    if (advanced) {
        if (!mesh.number_of_faces() || !CGAL::is_valid_polygon_mesh(mesh))
            throw std::invalid_argument("Expected a nonempty valid triangular surface for SDF");
        for (auto point:mesh.vertices())
            if (mesh.is_isolated(point))
                throw std::invalid_argument("SDF does not accept isolated points");
        std::vector<Mesh::Halfedge_index> nonmanifold;
        PMP::non_manifold_vertices(mesh,std::back_inserter(nonmanifold));
        if (!nonmanifold.empty()) throw std::invalid_argument("SDF requires manifold vertex fans");
    }
    return mesh;
}

Diameters write_shape_diameter(const Mesh& mesh,const Sdf_map& values,
                               const std::pair<double,double>& limits,bool normalized)
{
    if (!std::isfinite(limits.first) || !std::isfinite(limits.second) || limits.first>limits.second)
        throw std::runtime_error("Invalid CGAL shape diameter range");
    compas::RowMatrixXd result(mesh.number_of_faces(),1);
    for (auto face:mesh.faces()) result(face.idx(),0)=values[face];
    if (!result.allFinite() || (normalized && ((result.array()<0.).any() || (result.array()>1.).any())))
        throw std::runtime_error("Invalid shape diameter after postprocessing");
    return {std::move(result),limits.first,limits.second};
}

std::pair<double,double> postprocess_sdf(const Mesh& mesh,Sdf_map values,bool constant_zero)
{
    const double safe_limit=0.125*std::sqrt((std::numeric_limits<double>::max)()/
                                           static_cast<double>(mesh.number_of_faces()));
    bool any_valid=false;
    for (auto face:mesh.faces()) {
        const double value=values[face];
        if (!std::isfinite(value) || (value<0. && value!=-1.) || value>safe_limit)
            throw std::invalid_argument("Expected finite raw SDF >= 0 or -1 within the native numeric range");
        any_valid|=value>=0.;
    }
    if (!any_valid) throw std::invalid_argument("At least one raw SDF value must be available");
    auto range=CGAL::sdf_values_postprocessing(mesh,values);
    // CGAL 6.2.1 对等值场保留输入单位；此处仅在新入口定义归一化常量为零。
    if (constant_zero && std::isfinite(range.first) && range.first==range.second)
        for (auto face:mesh.faces()) values[face]=0.;
    return range;
}

Diameters shape_diameter_impl(VRef v,FRef f,int rays,double cone_angle,
                             bool normalized,bool allow_open,bool advanced)
{
    if (rays<1 || !std::isfinite(cone_angle) || cone_angle<=0. || cone_angle>=180.)
        throw std::invalid_argument("Expected positive rays and a cone angle between 0 and 180 degrees");
    if (allow_open && normalized)
        throw std::invalid_argument("Open-surface SDF is available only as raw distances");
    auto mesh=checked_sdf_mesh(v,f,advanced);
    if (!mesh.number_of_faces() || (!allow_open && !CGAL::is_closed(mesh)))
        throw std::invalid_argument("Shape diameter requires a closed triangle surface");
    auto values=mesh.add_property_map<Mesh::Face_index,double>("f:sdf",-1.).first;
    auto range=CGAL::sdf_values(mesh,values,cone_angle*std::numbers::pi_v<double>/180.,
                                static_cast<std::size_t>(rays),false);
    bool valid=false;
    for (auto face:mesh.faces()) {
        const auto value=values[face];
        if (!std::isfinite(value) || (value<0. && value!=-1.))
            throw std::runtime_error("Non-finite or invalid shape diameter");
        valid|=value>=0.;
    }
    if (!valid && !allow_open)
        throw std::runtime_error("No shape diameter could be computed; check outward orientation");
    if (normalized) range=advanced ? postprocess_sdf(mesh,values,true) : CGAL::sdf_values_postprocessing(mesh,values);
    return write_shape_diameter(mesh,values,range,normalized);
}

compas::RowMatrixXd shape_diameter(VRef v,FRef f,int rays,double cone_angle,bool normalized)
{
    return std::get<0>(shape_diameter_impl(v,f,rays,cone_angle,normalized,false,false));
}

Diameters shape_diameter_advanced(VRef v,FRef f,int rays,double cone_angle,bool normalized,bool allow_open)
{
    return shape_diameter_impl(v,f,rays,cone_angle,normalized,allow_open,true);
}

Diameters postprocess_shape_diameter(VRef v,FRef f,VRef data)
{
    auto mesh=checked_sdf_mesh(v,f,true);
    if (data.rows()!=f.rows() || data.cols()!=1)
        throw std::invalid_argument("Expected one raw SDF per original face row");
    auto values=mesh.add_property_map<Mesh::Face_index,double>("f:external_sdf",-1.).first;
    for (auto face:mesh.faces()) values[face]=data(face.idx(),0);
    return write_shape_diameter(mesh,values,postprocess_sdf(mesh,values,true),true);
}

std::tuple<compas::RowMatrixXi, std::size_t>
segment(VRef v, FRef f, VRef scores, int clusters, double smoothing, bool output_cluster_ids)
{
    if (f.rows() == 0 || clusters < 1 || clusters > f.rows()) {
        throw std::invalid_argument("clusters must be between 1 and the number of faces");
    }
    if (scores.cols() != 1 || scores.rows() != f.rows() || !scores.allFinite()
        || (scores.array() < 0.0).any() || (scores.array() > 1.0).any()) {
        throw std::invalid_argument("Expected one finite normalized score in [0, 1] per face");
    }
    if (!std::isfinite(smoothing) || smoothing < 0.0 || smoothing > 1.0) {
        throw std::invalid_argument("smoothing must be between 0 and 1");
    }
    if (clusters > 1) {
        // CGAL 6.2.1 seeds K-means++ after log-normalizing the scores.
        // Distinct raw scores can round to the same value in that transform.
        constexpr double alpha = 5.0;
        const double log_scale = std::log(alpha + 1.0);
        const auto requested_clusters = static_cast<std::size_t>(clusters);
        std::unordered_set<double> effective_scores;
        for (Eigen::Index i = 0; i < scores.rows() && effective_scores.size() < requested_clusters; ++i) {
            effective_scores.insert(std::log(scores(i, 0) * alpha + 1.0) / log_scale);
        }
        if (effective_scores.size() < requested_clusters) {
            throw std::invalid_argument("clusters cannot exceed the number of distinct effective scores");
        }
    }
    auto mesh = make_query_mesh(v, f);
    auto values = mesh.add_property_map<Mesh::Face_index, double>("f:sdf", 0.0).first;
    auto labels = mesh.add_property_map<Mesh::Face_index, std::size_t>("f:segments", 0).first;
    for (auto face : mesh.faces()) values[face] = scores(face.idx(), 0);
    const auto n = CGAL::segmentation_from_sdf_values(mesh, values, labels,
        static_cast<std::size_t>(clusters), smoothing, output_cluster_ids);
    compas::RowMatrixXi result(f.rows(), 1);
    for (auto face : mesh.faces()) {
        if (labels[face] >= n) throw std::runtime_error("Invalid segment index from CGAL");
        result(face.idx(), 0) = static_cast<int>(labels[face]);
    }
    return {std::move(result), n};
}
} // namespace

NB_MODULE(_mesh_segmentation, m)
{
    m.def("shape_diameter", &shape_diameter, "vertices"_a, "faces"_a, "rays"_a,
          "cone_angle"_a, "normalized"_a);
    m.def("shape_diameter_advanced",&shape_diameter_advanced,nb::call_guard<nb::gil_scoped_release>());
    m.def("postprocess_shape_diameter",&postprocess_shape_diameter,nb::call_guard<nb::gil_scoped_release>());
    m.def("segment", &segment, "vertices"_a, "faces"_a, "scores"_a, "clusters"_a, "smoothing"_a,
          "output_cluster_ids"_a = false);
}
