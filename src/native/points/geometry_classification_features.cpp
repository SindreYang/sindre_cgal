// CGAL Classification 的点云邻域局部协方差谱。
#include "compas.h"
#include <CGAL/Classification/Local_eigen_analysis.h>
#include <CGAL/Classification/Point_set_neighborhood.h>
#include <CGAL/Eigen_diagonalize_traits.h>
#include <CGAL/property_map.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <set>

namespace classification_bridge {
using Matrix=compas::RowMatrixXd;
using Rows=Eigen::Ref<const Matrix>;

namespace {
struct CheckedDiagonalize {
    using Eigen=CGAL::Eigen_diagonalize_traits<float,3>;
    static bool diagonalize_selfadjoint_covariance_matrix(const Eigen::Covariance_matrix& cov,
                                                           Eigen::Vector& values,Eigen::Matrix& vectors)
    {
        if (!Eigen::diagonalize_selfadjoint_covariance_matrix(cov,values,vectors)
            || !std::isfinite(values[2]) || !(values[2]>0))
            throw std::runtime_error("Neighborhood covariance is not representable in CGAL native float32");
        // 原始协方差为半正定，求解产生的极小负值只来自舍入。
        for (auto& x : values) x=(std::max)(0.f,x);
        return true;
    }
};
}

Matrix eigenfeatures(Rows points,int neighbors)
{
    using Point=compas::Point;
    using Points=std::vector<Point>;
    using Map=CGAL::Identity_property_map<Point>;
    using Neighborhood=CGAL::Classification::Point_set_neighborhood<compas::Kernel,Points,Map>;
    if (points.cols()!=3 || points.rows()<3 || points.rows()>(std::numeric_limits<int>::max)()
        || !points.allFinite() || neighbors<3 || neighbors>points.rows())
        throw std::invalid_argument("Expected finite (N,3) points with 3<=neighbors<=N");
    const Eigen::Vector3d lo=points.colwise().minCoeff(), hi=points.colwise().maxCoeff(), span=hi-lo;
    const double size=span.maxCoeff();
    if (!span.allFinite() || !(size>0))
        throw std::invalid_argument("Point extent is not representable");
    const Eigen::Vector3d center=lo+span/2;
    Points samples;
    samples.reserve(points.rows());
    std::set<Point> unique;
    for (Eigen::Index i=0;i<points.rows();++i) {
        const Eigen::Vector3d p=(points.row(i).transpose()-center)/size;
        const Point value(p.x(),p.y(),p.z());
        if (!unique.insert(value).second)
            throw std::invalid_argument("Positions must be distinct at their common scale");
        samples.push_back(value);
    }
    const Neighborhood neighborhood(samples,Map(),CGAL::Sequential_tag());
    const auto eigen=CGAL::Classification::Local_eigen_analysis::create_from_point_set(
        samples,Map(),neighborhood.k_neighbor_query(neighbors),CGAL::Sequential_tag(),CheckedDiagonalize());
    Matrix result(points.rows(),3);
    for (Eigen::Index i=0;i<points.rows();++i) {
        auto values=eigen.eigenvalue(i);
        std::sort(values.begin(),values.end());
        for (Eigen::Index j=0;j<3;++j) result(i,j)=values[j];
    }
    if (!result.allFinite())
        throw std::runtime_error("CGAL returned a nonfinite covariance spectrum");
    return result;
}
}
