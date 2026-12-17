#include "classification_modes_common.h"
#include "checked_mesh_query.h"
#include <CGAL/Classification/Mesh_feature_generator.h>
#include <CGAL/Classification/Point_set_feature_generator.h>
#include <CGAL/Classification/property_maps.h>
#include <CGAL/Eigen_diagonalize_traits.h>
#include <array>

namespace {
using namespace classification_modes;

struct Checked_diagonalize : CGAL::Eigen_diagonalize_traits<float,3> {
    using Base=CGAL::Eigen_diagonalize_traits<float,3>;
    static bool diagonalize_selfadjoint_covariance_matrix(const Base::Covariance_matrix& cov,
        Base::Vector& values,Base::Matrix& vectors)
    {
        if (!Base::diagonalize_selfadjoint_covariance_matrix(cov,values,vectors)
            || !std::isfinite(values[2]) || !(values[2]>0.f))
            throw std::runtime_error("Local covariance is not usable in float32");
        for (auto& x:values) x=(std::max)(0.f,x);
        return true;
    }
};

template<class Bbox>
float check_grid(double candidate,int scales,const Bbox& box)
{
    if (!std::isfinite(candidate) || candidate<1e-18 || candidate>1e15 || scales<1 || scales>8)
        throw std::invalid_argument("Expected a usable positive voxel size and 1 to 8 scales");
    const float resolution=static_cast<float>(candidate);
    const double width=std::ceil((box.xmax()-box.xmin())/resolution)+1.;
    const double height=std::ceil((box.ymax()-box.ymin())/resolution)+1.;
    if (!std::isfinite(width*height) || width*height>2000000.)
        throw std::overflow_error("Classification grid exceeds its cell budget");
    return resolution;
}

Named_features multiscale(Rows xyz,int scales,double voxel)
{
    using Neighbors=C::Point_set_neighborhood<K,Points,Pmap>;
    using Generator=C::Point_set_feature_generator<K,Points,Pmap,CGAL::Sequential_tag,Checked_diagonalize>;
    const auto points=load_points(xyz,3);
    if (scales<1 || scales>8 || xyz.rows()*double(scales)*10.>10000000.)
        throw std::overflow_error("Point classification features exceed the requested shape or budget");
    if (voxel==0.) {
        const Neighbors neighborhoods(points,Pmap{},CGAL::Sequential_tag());
        const auto eigen=C::Local_eigen_analysis::create_from_point_set(
            points,Pmap{},neighborhoods.k_neighbor_query(12),CGAL::Sequential_tag(),Checked_diagonalize());
        voxel=eigen.mean_range();
    }
    const auto box=CGAL::bbox_3(points.begin(),points.end());
    const float resolution=check_grid(voxel,scales,box);
    if (scales>1) {
        const double largest=std::ldexp(double(resolution),scales-1);
        std::set<std::array<double,3>> cols;
        for (const auto& p:points) {
            cols.insert({std::floor(p.x()/largest),std::floor(p.y()/largest),std::floor(p.z()/largest)});
            if (cols.size()>=3) break;
        }
        if (cols.size()<3)
            throw std::invalid_argument("The coarsest scale has fewer than three occupied voxels");
    }
    Generator generator(points,Pmap{},scales,resolution);
    C::Feature_set features;
    generator.generate_point_based_features(features);
    return read_features(features,points.size());
}

Named_features mesh_features(Rows v,IRows f,int scales,double voxel)
{
    if (v.cols()!=3 || !v.allFinite() || (v.size() && v.cwiseAbs().maxCoeff()>1e15)
        || f.rows()<1 || f.rows()>max_index/3 || scales<1 || scales>8
        || f.rows()*double(scales)*12.>10000000.)
        throw std::invalid_argument("Invalid mesh feature inputs or feature budget");
    using Mesh=mesh_query::Mesh;
    using Map=C::Face_descriptor_to_center_of_mass_map<Mesh>;
    using Generator=C::Mesh_feature_generator<K,Mesh,Map,CGAL::Sequential_tag,Checked_diagonalize>;
    auto mesh=mesh_query::make_query_mesh(v,f);
    const Map map(&mesh);
    Points centers;
    centers.reserve(mesh.number_of_faces());
    for (const auto f:faces(mesh)) centers.push_back(get(map,f));
    if (voxel==0.) {
        const C::Mesh_neighborhood<Mesh> neighbors(mesh);
        const auto eigen=C::Local_eigen_analysis::create_from_face_graph(
            mesh,neighbors.n_ring_neighbor_query(1),CGAL::Sequential_tag(),Checked_diagonalize());
        voxel=eigen.mean_range();
    }
    const auto box=CGAL::bbox_3(centers.begin(),centers.end());
    const float resolution=check_grid(voxel,scales,box);
    Generator generator(mesh,map,scales,resolution);
    C::Feature_set features;
    generator.generate_face_based_features(features);
    generator.generate_point_based_features(features);
    return read_features(features,mesh.number_of_faces());
}
}

void register_classification_features(nb::module_& m)
{
    m.def("multiscale_features",&multiscale,nb::call_guard<nb::gil_scoped_release>());
    m.def("mesh_features",&mesh_features,nb::call_guard<nb::gil_scoped_release>());
}
