// 用 CGAL Shape_regularization 按点集支持关系正规化现有平面。
#include "compas.h"
#include <CGAL/Shape_regularization/regularize_planes.h>
#include <boost/property_map/function_property_map.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
using K=compas::Kernel;
using Matrix=compas::RowMatrixXd;
using RowRef=Eigen::Ref<const Matrix>;

struct Index_lookup {
    const std::vector<int>* labels=nullptr;
    int operator()(std::size_t i) const { return (*labels)[i]; }
};

Matrix regularize(RowRef points, RowRef equations, Eigen::Ref<const Eigen::VectorXi> labels,
                  bool parallel, bool orthogonal, bool coplanar, bool symmetry,
                  const Eigen::Vector3d& axis, double max_angle, double max_offset)
{
    if (points.cols()!=3 || equations.cols()!=4 || labels.rows()!=points.rows()
        || points.rows()==0 || equations.rows()==0 || !points.allFinite() || !equations.allFinite()
        || equations.rows()>(std::numeric_limits<int>::max)())
        throw std::invalid_argument("Expected finite (N,3) points, (M,4) planes and N labels");
    if (!std::isfinite(max_angle) || max_angle<=0. || max_angle>=45.
        || !std::isfinite(max_offset) || max_offset<0.)
        throw std::invalid_argument("Invalid regularization angle or offset");
    // 固定版 CGAL 的正交分支会用对称轴构造交线；零向量会使它不生效。
    if (orthogonal && !symmetry)
        throw std::invalid_argument("CGAL orthogonality requires an explicit symmetry axis");
    if (coplanar && !parallel)
        throw std::invalid_argument("CGAL coplanarity requires parallel clustering");
    Eigen::Vector3d direction=Eigen::Vector3d::UnitZ();
    if (symmetry) {
        const double s=axis.cwiseAbs().maxCoeff();
        if (!axis.allFinite() || s==0.)
            throw std::invalid_argument("Expected a finite nonzero symmetry axis");
        direction=axis/s;
        direction.normalize();
    }
    Matrix normalized(equations.rows(),4);
    for (Eigen::Index i=0;i<equations.rows();++i) {
        const auto input_normal=equations.row(i).head<3>();
        const double s=input_normal.cwiseAbs().maxCoeff();
        if (s==0.) throw std::invalid_argument("Plane normal must be nonzero");
        const Eigen::Vector3d unit=input_normal/s;
        const double norm=unit.norm();
        normalized.row(i).head<3>()=unit/norm;
        normalized(i,3)=(equations(i,3)/s)/norm;
    }
    if (!normalized.allFinite())
        throw std::invalid_argument("Plane offset is not representable after normal normalization");
    // 全体使用同一尺度，角度和世界距离的相对权重维持不变。
    double scale=(std::max)(normalized.col(3).cwiseAbs().maxCoeff(), coplanar?max_offset:0.);
    std::vector<int> sample_labels;
    std::vector<std::size_t> support(equations.rows(),0);
    sample_labels.reserve(points.rows());
    for (Eigen::Index i=0;i<points.rows();++i) {
        const int label=labels(i);
        if (label < -1 || label>=equations.rows())
            throw std::invalid_argument("Plane label out of range");
        if (label==-1) continue;
        ++support[label];
        scale=(std::max)(scale,points.row(i).cwiseAbs().maxCoeff());
        sample_labels.push_back(label);
    }
    if (std::find(support.begin(),support.end(),0)!=support.end())
        throw std::invalid_argument("Every plane requires at least one assigned point");
    if (scale==0.) scale=1.;
    const double local_offset=coplanar?max_offset/scale:0.;
    if (coplanar && max_offset>0. && !std::isnormal(local_offset))
        throw std::invalid_argument("Coplanarity offset is not representable at the sample scale");

    std::vector<K::Point_3> samples;
    samples.reserve(sample_labels.size());
    for (Eigen::Index i=0;i<points.rows();++i) {
        if (labels(i)==-1) continue;
        samples.emplace_back(points(i,0)/scale,points(i,1)/scale,points(i,2)/scale);
    }
    std::vector<K::Plane_3> planes;
    planes.reserve(equations.rows());
    for (Eigen::Index i=0;i<equations.rows();++i)
        planes.emplace_back(normalized(i,0),normalized(i,1),normalized(i,2),normalized(i,3)/scale);
    const auto indices = boost::make_function_property_map<std::size_t,int>(Index_lookup{&sample_labels});
    CGAL::Shape_regularization::Planes::regularize_planes(
        planes,samples,CGAL::parameters::plane_index_map(indices)
            .regularize_parallelism(parallel).regularize_orthogonality(orthogonal)
            .regularize_coplanarity(coplanar).regularize_axis_symmetry(symmetry)
            .maximum_angle(max_angle).maximum_offset(local_offset)
            .symmetry_direction(K::Vector_3(direction.x(),direction.y(),direction.z())));
    Matrix result(equations.rows(),4);
    for (Eigen::Index i=0;i<result.rows();++i) {
        const auto& p=planes[i];
        Eigen::Vector3d n(p.a(),p.b(),p.c());
        double norm=n.stableNorm(), d=p.d();
        if (!std::isfinite(norm) || norm==0. || !std::isfinite(d))
            throw std::runtime_error("CGAL produced an invalid regularized plane");
        if (n.dot(normalized.row(i).head<3>())<0.) norm=-norm;
        result.row(i).head<3>()=n/norm;
        result(i,3)=(d/norm)*scale;
    }
    if (!result.allFinite())
        throw std::runtime_error("CGAL regularized plane coefficients exceed float64 range");
    return result;
}
}

NB_MODULE(_regularize_planes,m) { m.def("regularize",&regularize); }
