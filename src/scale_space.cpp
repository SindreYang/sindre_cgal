// CGAL 尺度空间重建：平滑后建面，保留与原始输入逐行对应的索引。
#include "compas.h"

#include <CGAL/Polygon_mesh_processing/polygon_soup_to_polygon_mesh.h>
#include <CGAL/Scale_space_surface_reconstruction_3.h>
#include <CGAL/Scale_space_reconstruction_3/Advancing_front_mesher.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <numbers>
#include <optional>
#include <set>
#include <stdexcept>
#include <tuple>

namespace compas {
void smooth_scale_space_jet(std::vector<Point>::iterator first, std::vector<Point>::iterator last,
                            unsigned int neighbors);
}

namespace {

using CGAL::Scale_space_reconstruction_3::Advancing_front_mesher;
using CGAL::Scale_space_reconstruction_3::Alpha_shape_mesher;
using CGAL::Scale_space_reconstruction_3::Weighted_PCA_smoother;
using compas::Kernel;
using compas::Point;

// 检查平滑前后点集，避免重合点在剖分中被合并而丢失原始行号对应。
template<typename Iterator>
bool valid_points(Iterator first, Iterator last)
{
    std::set<Point> unique;
    bool has_area = false;
    const Point& a = *first;
    const Point& b = *std::next(first);
    for (; first != last; ++first) {
        const Point& p = *first;
        if (!std::isfinite(p.x()) || !std::isfinite(p.y()) || !std::isfinite(p.z()) ||
            !unique.insert(p).second) {
            return false;
        }
        has_area = has_area || !CGAL::collinear(a, b, p);
    }
    return has_area;
}

// 固定三维 Alpha 建面只接受至少四个不共面的支撑点。
template<typename Iterator>
bool spans_volume(Iterator first, Iterator last)
{
    const Point& a = *first++;
    const Point& b = *first++;
    const auto c = std::find_if(first, last, [&](const Point& p) {
        return !CGAL::collinear(a, b, p);
    });
    return c != last && std::any_of(std::next(c), last, [&](const Point& p) {
        return !CGAL::coplanar(a, b, *c, p);
    });
}

// 一次返回平滑坐标及可同时索引两套坐标的面，不修改输入数组。
auto reconstruct_data(Eigen::Ref<const compas::RowMatrixXd> xyz, int iterations, double radius,
                      double max_edge_length, double ratio, double beta, bool use_alpha_shape,
                      double alpha_radius, bool force_manifold, int jet_neighbors,
                      bool return_shells, double border_angle)
{
    const auto limit = (std::numeric_limits<int>::max)();
    if (xyz.cols() != 3 || xyz.rows() < 4 || xyz.rows() > limit) {
        throw std::invalid_argument("Expected at least four Nx3 points with 32-bit row indices");
    }
    if (iterations < 1 || !std::isfinite(radius) || radius < 0 ||
        (radius > 0 && (!std::isfinite(radius * radius) || radius * radius == 0))) {
        throw std::invalid_argument("Expected positive iterations and a valid smoothing radius (0 = auto)");
    }
    if (!std::isfinite(max_edge_length) || max_edge_length < 0 ||
        !std::isfinite(ratio) || ratio <= 0 ||
        !std::isfinite(beta) || beta <= 0 || beta >= std::numbers::pi / 2) {
        throw std::invalid_argument("Invalid advancing-front mesher parameters");
    }
    if (!std::isfinite(alpha_radius) || alpha_radius < 0 ||
        (alpha_radius > 0 && (!std::isfinite(alpha_radius * alpha_radius) || alpha_radius * alpha_radius == 0))) {
        throw std::invalid_argument("Expected a valid alpha radius (0 = smoothing radius)");
    }
    if ((use_alpha_shape && (max_edge_length != 0 || ratio != 5.0 || beta != 0.52)) ||
        (!use_alpha_shape && (alpha_radius != 0 || force_manifold))) {
        throw std::invalid_argument("Mesher options do not match the selected mesher");
    }
    if (!std::isfinite(border_angle) || border_angle<=0 || border_angle>180 ||
        (!use_alpha_shape && return_shells) || (!force_manifold && border_angle!=45.0))
        throw std::invalid_argument("Shell diagnostics require alpha_shape; custom angle requires force_manifold");
    // 0 保留原生旧入口默认，-1 用至多 12 个近邻；二次拟合至少取六个。
    const bool use_jet = jet_neighbors != 0;
    const auto neighbors = jet_neighbors == -1 ? std::min<Eigen::Index>(12, xyz.rows() - 1) : jet_neighbors;
    if (use_jet && (neighbors < 6 || neighbors >= xyz.rows() || radius != 0)) {
        throw std::invalid_argument("Jet smoothing requires 6 <= jet_neighbors < point count and no smoothing_radius");
    }
    if (use_jet && use_alpha_shape && alpha_radius == 0) {
        throw std::invalid_argument("Jet smoothing with alpha-shape meshing requires explicit alpha_radius");
    }
    std::vector<Point> original;
    original.reserve(xyz.rows());
    for (Eigen::Index i = 0; i < xyz.rows(); ++i) {
        original.emplace_back(xyz(i, 0), xyz(i, 1), xyz(i, 2));
    }
    if (!valid_points(original.cbegin(), original.cend())) {
        throw std::invalid_argument("Points must be finite, unique and not collinear");
    }
    if (use_alpha_shape && !spans_volume(original.cbegin(), original.cend())) {
        throw std::invalid_argument("Alpha-shape meshing needs non-coplanar input points");
    }
    CGAL::Scale_space_surface_reconstruction_3<Kernel> reconstruction(original.begin(), original.end());
    std::optional<Weighted_PCA_smoother<Kernel>> smoother;
    if (!use_jet) {
        if (radius == 0) {
            smoother.emplace(static_cast<unsigned>(std::min<Eigen::Index>(12, xyz.rows() - 1)), 300);
        } else {
            smoother.emplace(radius * radius);
        }
    }
    for (int step = 0; step < iterations; ++step) {
        if (use_jet) {
            reconstruction.increase_scale(1, [neighbors](auto first, auto last) {
                compas::smooth_scale_space_jet(first, last, static_cast<unsigned>(neighbors));
            });
        } else {
            reconstruction.increase_scale(1, *smoother);
        }
        const auto first = reconstruction.points_begin();
        const auto last = reconstruction.points_end();
        if (std::distance(first, last) != xyz.rows() || !valid_points(first, last)) {
            throw std::runtime_error("Scale-space smoothing produced duplicate, collinear or non-finite points");
        }
    }
    const auto begin = reconstruction.points_begin();
    Eigen::VectorXi shells(0);
    compas::RowMatrixXi garbage(0,3);
    if (use_alpha_shape) {
        if (!spans_volume(begin, reconstruction.points_end())) {
            throw std::runtime_error("Alpha-shape meshing needs non-coplanar smoothed points");
        }
        const double squared_radius = alpha_radius == 0 ? smoother->squared_radius() : alpha_radius * alpha_radius;
        if (!std::isfinite(squared_radius) || squared_radius <= 0) {
            throw std::runtime_error("Could not determine a positive finite squared alpha radius");
        }
        Alpha_shape_mesher<Kernel> mesher(squared_radius,return_shells,force_manifold,border_angle);
        reconstruction.reconstruct_surface(mesher);
        if (return_shells) {
            const auto limit_size=static_cast<std::size_t>(limit);
            if (mesher.number_of_shells()>=limit_size)
                throw std::runtime_error("Alpha shell count exceeds int32 indices");
            shells.resize(mesher.number_of_shells()+1);
            shells(0)=0;
            std::size_t offset=0;
            for (std::size_t j=0;j<mesher.number_of_shells();++j) {
                const auto n=std::distance(mesher.shell_begin(j),mesher.shell_end(j));
                if (n<0 || static_cast<std::size_t>(n)>limit_size-offset)
                    throw std::runtime_error("Invalid alpha shell face range");
                offset+=static_cast<std::size_t>(n);
                shells(j+1)=static_cast<int>(offset);
            }
            if (offset!=reconstruction.number_of_facets())
                throw std::runtime_error("Native alpha shell offsets do not cover the output");
            const auto n=std::distance(mesher.garbage_begin(),mesher.garbage_end());
            if (n<0 || n>limit) throw std::runtime_error("Invalid alpha discard face count");
            garbage.resize(n,3);
            Eigen::Index j=0;
            for (auto it=mesher.garbage_begin();it!=mesher.garbage_end();++it,++j) {
                for (int k=0;k<3;++k) {
                    const auto id=static_cast<std::size_t>((*it)[k]);
                    if (id>=original.size()) throw std::runtime_error("Invalid alpha discard face index");
                    garbage(j,k)=static_cast<int>(id);
                }
            }
        }
    } else {
        reconstruction.reconstruct_surface(Advancing_front_mesher<Kernel>(max_edge_length, ratio, beta));
    }
    const auto nfaces = std::distance(reconstruction.facets_begin(), reconstruction.facets_end());
    if (nfaces <= 0 || nfaces > limit) {
        throw std::runtime_error("Scale-space meshing produced no triangles or exceeded the index limit");
    }
    compas::RowMatrixXi faces(nfaces, 3);
    Eigen::Index i = 0;
    for (auto f = reconstruction.facets_begin(); f != reconstruction.facets_end(); ++f, ++i) {
        const auto [a, b, c] = *f;
        if (a >= original.size() || b >= original.size() || c >= original.size() ||
            CGAL::collinear(begin[a], begin[b], begin[c]) ||
            CGAL::collinear(original[a], original[b], original[c])) {
            throw std::runtime_error("Scale-space meshing produced an invalid triangle on smoothed or original points");
        }
        faces.row(i) << static_cast<int>(a), static_cast<int>(b), static_cast<int>(c);
    }
    if (force_manifold) {
        // 不以仅边计数代替点邻域检查；复检 CGAL 实际返回的整组面。
        const std::vector<std::array<std::size_t, 3>> polygons(
            reconstruction.facets_begin(), reconstruction.facets_end());
        std::set<std::array<std::size_t, 3>> keys;
        for (auto key : polygons) {
            std::sort(key.begin(), key.end());
            if (!keys.insert(key).second) {
                throw std::runtime_error("Manifold alpha meshing produced coincident faces");
            }
        }
        if (!CGAL::Polygon_mesh_processing::is_polygon_soup_a_polygon_mesh(polygons)) {
            throw std::runtime_error("Alpha meshing did not produce an oriented manifold surface");
        }
    }
    compas::RowMatrixXd smoothed(xyz.rows(), 3);
    for (i = 0; i < xyz.rows(); ++i) {
        const auto& p = begin[i];
        smoothed.row(i) << p.x(), p.y(), p.z();
    }
    return std::make_tuple(std::move(smoothed),std::move(faces),std::move(shells),std::move(garbage));
}

auto reconstruct(Eigen::Ref<const compas::RowMatrixXd> xyz, int iterations, double radius,
                 double max_edge_length, double ratio, double beta,
                 bool use_alpha_shape, double alpha_radius, bool force_manifold, int jet_neighbors)
{
    auto [coordinates,faces,shells,garbage]=reconstruct_data(
        xyz,iterations,radius,max_edge_length,ratio,beta,use_alpha_shape,alpha_radius,force_manifold,
        jet_neighbors,false,45.);
    return std::make_tuple(std::move(coordinates),std::move(faces));
}

} // namespace

NB_MODULE(_scale_space, m)
{
    m.def("reconstruct", &reconstruct, "points"_a, "iterations"_a, "smoothing_radius"_a,
          "max_edge_length"_a, "radius_ratio_bound"_a, "beta"_a,
          "use_alpha_shape"_a, "alpha_radius"_a, "force_manifold"_a, "jet_neighbors"_a = 0);
    m.def("reconstruct_data", &reconstruct_data, "points"_a, "iterations"_a, "smoothing_radius"_a,
          "max_edge_length"_a, "radius_ratio_bound"_a, "beta"_a,
          "use_alpha_shape"_a, "alpha_radius"_a, "force_manifold"_a, "jet_neighbors"_a,
          "return_shells"_a, "border_angle"_a);
}
