// 用 CGAL 混合复形生成加权球 Skin Surface，原生支持收缩和曲面细分。
#include "skin_surface_validation.h"
#include <CGAL/Skin_surface_3.h>
#include <CGAL/Union_of_balls_3.h>
#include <CGAL/mesh_skin_surface_3.h>
#include <CGAL/subdivide_skin_surface_mesh_3.h>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {
using K = compas::Kernel;
using Traits = CGAL::Skin_surface_traits_3<K>;
using Polyhedron = CGAL::Polyhedron_3<K>;
using Vec3 = Eigen::Vector3d;

template<class Surface>
void mesh_surface(const Surface& surface, Polyhedron& mesh, int levels, std::size_t max_faces)
{
    surface.mesh_surface_3(mesh);
    if (mesh.size_of_facets() == 0)
        throw std::runtime_error("CGAL Skin Surface returned no faces");
    if (mesh.size_of_facets() > max_faces)
        throw std::runtime_error("Skin Surface exceeded max_faces at the base level");
    for (int i=0;i<levels;++i) {
        // 每条边插入一点，原生细分将每个三角面分成四片。
        if (mesh.size_of_facets() > max_faces/4)
            throw std::runtime_error("Skin Surface subdivision would exceed max_faces");
        surface.subdivide_mesh_3(mesh);
        if (mesh.size_of_facets() > max_faces)
            throw std::runtime_error("Skin Surface subdivision exceeded max_faces");
    }
}

auto make_skin(Eigen::Ref<const compas::RowMatrixXd> centers, Eigen::Ref<const Eigen::VectorXd> weights,
               double shrink, bool grow_balls, int subdivisions, int max_faces)
{
    if (centers.cols()!=3 || centers.rows()==0 || weights.rows()!=centers.rows()
        || !centers.allFinite() || !weights.allFinite() || (weights.array()<=0.).any())
        throw std::invalid_argument("Expected nonempty finite (N,3) centers and N positive squared radii");
    if (!std::isfinite(shrink) || shrink<=0. || shrink>1. || 1./shrink > 1e8)
        throw std::invalid_argument("Expected a numerically usable shrink_factor in [1e-8,1]");
    if (subdivisions<0 || subdivisions>8 || max_faces<4
        || max_faces > (std::numeric_limits<int>::max)()/3)
        throw std::invalid_argument("Invalid subdivision level or max_faces budget");

    // 将输入整体平移及等比缩放至局部坐标，避免大坐标的消去与溢出。
    Vec3 origin;
    for (int j=0;j<3;++j)
        origin(j) = std::midpoint(centers.col(j).minCoeff(),centers.col(j).maxCoeff());
    const compas::RowMatrixXd local = centers.rowwise()-origin.transpose();
    const double scale = (std::max)(local.cwiseAbs().maxCoeff(),std::sqrt(weights.maxCoeff()));
    if (!std::isfinite(scale) || scale==0.)
        throw std::invalid_argument("Skin Surface coordinates cannot be normalized");
    std::vector<K::Weighted_point_3> points;
    points.reserve(centers.rows());
    for (Eigen::Index i=0;i<centers.rows();++i) {
        const Vec3 p = local.row(i) / scale;
        const double radius = std::sqrt(weights(i))/scale;
        const double weight = radius*radius;
        if (!p.allFinite() || !std::isnormal(weight))
            throw std::invalid_argument("Skin Surface weights are not representable at the center scale");
        points.emplace_back(K::Point_3(p.x(),p.y(),p.z()),weight);
    }

    Polyhedron mesh;
    if (shrink == 1.) {
        // CGAL 定义的极限情况为加权球并集。
        const CGAL::Union_of_balls_3<Traits> surface(points.begin(),points.end());
        mesh_surface(surface,mesh,subdivisions,static_cast<std::size_t>(max_faces));
    } else {
        const CGAL::Skin_surface_3<Traits> surface(points.begin(),points.end(),shrink,grow_balls);
        mesh_surface(surface,mesh,subdivisions,static_cast<std::size_t>(max_faces));
    }

    if (!mesh.is_closed() || !mesh.is_pure_triangle()
        || mesh.size_of_vertices() > static_cast<std::size_t>((std::numeric_limits<int>::max)()))
        throw std::runtime_error("CGAL Skin Surface is not a closed indexed triangle mesh");
    compas::RowMatrixXd v(mesh.size_of_vertices(),3);
    compas::RowMatrixXi f(mesh.size_of_facets(),3);
    std::map<const void*,int> index;
    int i=0;
    for (auto p=mesh.vertices_begin();p!=mesh.vertices_end();++p,++i) {
        index.emplace(&*p,i);
        v.row(i) << std::fma(scale,p->point().x(),origin.x()),
                    std::fma(scale,p->point().y(),origin.y()),
                    std::fma(scale,p->point().z(),origin.z());
    }
    i=0;
    for (auto face=mesh.facets_begin();face!=mesh.facets_end();++face,++i) {
        auto h=face->facet_begin();
        for (int j=0;j<3;++j,++h) f(i,j)=index.at(&*h->vertex());
    }
    auto components = skin_surface_output::validate(v,f);
    return std::make_tuple(std::move(v),std::move(f),std::move(components));
}
}

NB_MODULE(_skin_surface,m) { m.def("mesh",&make_skin); }
