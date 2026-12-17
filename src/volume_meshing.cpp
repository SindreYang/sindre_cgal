// CGAL Mesh_3 的闭合三角壳约束体网格，输出正向单元和朝外边界。
#include "volume_meshing_input.h"
#include "volume_meshing_c3t3.h"
#include <CGAL/Mesh_criteria_3.h>
#include <CGAL/make_mesh_3.h>
#include <array>
#include <cmath>
#include <map>
#include <string>
#include <vector>

namespace {
using K = compas::Kernel;
using Domain = volume_meshing::Mesh_domain;
using Tr = volume_meshing::Mesh_triangulation;
using Complex = volume_meshing::Mesh_complex;

auto tetrahedralize(mesh_query::VRef V, mesh_query::FRef F, double edge_size, double facet_size,
                    double facet_distance, double cell_size, double facet_angle,
                    double cell_radius_edge_ratio, double feature_angle, int max_vertices,
                    unsigned seed,bool return_features)
{
    const auto positive = [](double x) { return std::isfinite(x) && x > 0.; };
    if (!positive(edge_size) || !positive(facet_size) || !positive(facet_distance)
        || !positive(cell_size) || !positive(facet_angle) || facet_angle > 30.
        || !positive(cell_radius_edge_ratio) || cell_radius_edge_ratio < 2.
        || !positive(feature_angle) || feature_angle >= 180. || max_vertices < 4)
        throw std::invalid_argument("Invalid Mesh_3 sizes, quality criteria or vertex budget");
    auto boundary = volume_meshing::checked_boundary(V,F);
    CGAL::Random rng(seed);
    Domain domain(boundary, &rng);
    domain.detect_features(feature_angle);
    namespace params = CGAL::parameters;
    const CGAL::Mesh_criteria_3<Tr> criteria(
        params::edge_size(edge_size).facet_angle(facet_angle).facet_size(facet_size)
            .facet_distance(facet_distance).cell_radius_edge_ratio(cell_radius_edge_ratio)
            .cell_size(cell_size));
    CGAL::Mesh_error_code error = CGAL::CGAL_MESH_3_NO_ERROR;
    auto mesh = CGAL::make_mesh_3<Complex>(
        domain, criteria, params::no_perturb().no_exude().manifold()
            .mesh_options(params::mesh_3_options(params::maximal_number_of_vertices(std::size_t(max_vertices))
                              .pointer_to_error_code(&error)).v));
    if (error != CGAL::CGAL_MESH_3_NO_ERROR)
        throw std::runtime_error("Mesh_3: " + CGAL::mesh_error_string(error));
    const auto n = mesh.number_of_cells_in_complex();
    const auto limit = (std::numeric_limits<int>::max)();
    if (n == 0 || n > static_cast<std::size_t>(limit)
        || mesh.number_of_facets_in_complex() > static_cast<std::size_t>(limit))
        throw std::runtime_error("Mesh_3 returned no interior tetrahedra or exceeded index capacity");
    compas::RowMatrixXi T(n,4);
    Eigen::VectorXi regions(n);
    std::vector<K::Point_3> points;
    std::map<Tr::Vertex_handle,int> index;
    const auto vertex_index = [&](Tr::Vertex_handle v) {
        if (const auto it = index.find(v); it != index.end()) return it->second;
        if (points.size() >= static_cast<std::size_t>(limit))
            throw std::overflow_error("Mesh_3 vertex indices exceed int32");
        const auto& p = v->point().point();
        if (!std::isfinite(p.x()) || !std::isfinite(p.y()) || !std::isfinite(p.z()))
            throw std::runtime_error("Mesh_3 returned nonfinite coordinates");
        const int id = static_cast<int>(points.size());
        points.push_back(p);
        index.emplace(v,id);
        return id;
    };
    compas::RowMatrixXi B(mesh.number_of_facets_in_complex(),3);
    Eigen::VectorXi patches(B.rows());
    Eigen::Index r=0, br=0;
    for (auto c=mesh.cells_in_complex_begin(); c!=mesh.cells_in_complex_end(); ++c,++r) {
        const Tr::Cell_handle cell = c;
        for (int i=0;i<4;++i) T(r,i) = vertex_index(cell->vertex(i));
        const auto sign = CGAL::orientation(points[T(r,0)],points[T(r,1)],points[T(r,2)],points[T(r,3)]);
        if (sign == CGAL::COPLANAR)
            throw std::runtime_error("Mesh_3 returned a degenerate tetrahedron");
        if (sign == CGAL::NEGATIVE) std::swap(T(r,0), T(r,1));
        regions(r) = mesh.subdomain_index(cell);
        for (int i=0;i<4;++i) {
            const Tr::Facet facet(cell,i);
            if (mesh.is_in_complex(cell->neighbor(i))) continue;
            if (!mesh.is_in_complex(facet) || br >= B.rows())
                throw std::runtime_error("Mesh_3 exterior facet does not match the surface complex");
            std::array<int,3> ids{};
            for (int j=0,k=0;j<4;++j) if (j!=i) ids[k++] = vertex_index(cell->vertex(j));
            const int opposite=vertex_index(cell->vertex(i));
            if (CGAL::orientation(points[ids[0]],points[ids[1]],points[ids[2]],points[opposite]) == CGAL::POSITIVE)
                std::swap(ids[0],ids[1]);
            B.row(br) << ids[0], ids[1], ids[2];
            patches(br++) = mesh.surface_patch_index(facet);
        }
    }
    if (br != B.rows() || br == 0)
        throw std::runtime_error("Mesh_3 boundary is inconsistent with interior cells");
    compas::RowMatrixXd P(points.size(),3);
    for (std::size_t i=0;i<points.size();++i) P.row(i) << points[i].x(),points[i].y(),points[i].z();
    std::pair<compas::RowMatrixXi,Eigen::VectorXi> features;
    if (return_features) features=volume_meshing::convert_mesh_features(std::move(mesh),P,T,regions);
    return std::make_tuple(std::move(P),std::move(T),std::move(regions),std::move(B),std::move(patches),
                           std::move(features.first),std::move(features.second));
}
}

NB_MODULE(_volume_meshing,m) {
    m.def("tetrahedralize",[](mesh_query::VRef V,mesh_query::FRef F,double edge_size,double facet_size,
                            double facet_distance,double cell_size,double facet_angle,double ratio,
                            double feature_angle,int max_vertices,unsigned seed) {
        auto [p,t,r,b,s,edges,corners]=tetrahedralize(V,F,edge_size,facet_size,facet_distance,cell_size,
                                                   facet_angle,ratio,feature_angle,max_vertices,seed,false);
        return std::make_tuple(std::move(p),std::move(t),std::move(r),std::move(b),std::move(s));
    });
    m.def("tetrahedralize_with_features",[](mesh_query::VRef V,mesh_query::FRef F,double edge_size,double facet_size,
                                          double facet_distance,double cell_size,double facet_angle,double ratio,
                                          double feature_angle,int max_vertices,unsigned seed) {
        return tetrahedralize(V,F,edge_size,facet_size,facet_distance,cell_size,facet_angle,ratio,
                              feature_angle,max_vertices,seed,true);
    });
}
