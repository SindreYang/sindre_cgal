// 局部 Monge 曲面拟合：曲率和主方向，不重复法向估计接口。
#include "compas.h"
#include <CGAL/Monge_via_jet_fitting.h>
#include <Eigen/Eigenvalues>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {
using K = CGAL::Simple_cartesian<double>;

auto fit(Eigen::Ref<const compas::RowMatrixXd> points, const Eigen::Vector3d& hint,
         int degree, int order)
{
    if (degree < 2 || degree > 4 || order < 2 || order > degree
        || points.cols() != 3 || points.rows() < (degree+1)*(degree+2)/2
        || points.rows() > std::numeric_limits<int>::max()
        || !points.allFinite() || !hint.allFinite() || hint.cwiseAbs().maxCoeff() == 0.)
        throw std::invalid_argument("Invalid neighborhood, orientation normal, degree or order");
    // 中心固定为待估点（第 0 行）；统一尺度避免坐标偏移和量纲影响。
    const Eigen::Vector3d center = points.row(0);
    compas::RowMatrixXd x = points.rowwise() - center.transpose();
    const double scale = x.cwiseAbs().maxCoeff();
    if (!std::isfinite(scale) || scale <= 0.)
        throw std::invalid_argument("Neighborhood has no usable extent");
    x /= scale;
    const compas::RowMatrixXd centered = x.rowwise() - x.colwise().mean();
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> axes(centered.transpose()*centered);
    if (axes.info()!=Eigen::Success || axes.eigenvalues()[1] <= axes.eigenvalues()[2]*1e-12)
        throw std::invalid_argument("Neighborhood is effectively collinear");
    std::vector<K::Point_3> samples;
    samples.reserve(x.rows());
    for (Eigen::Index i=0; i<x.rows(); ++i)
        samples.emplace_back(x(i,0),x(i,1),x(i,2));
    CGAL::Monge_via_jet_fitting<K> jet;
    auto form = jet(samples.begin(), samples.end(), degree, order);
    const double condition = jet.condition_number();
    if (!std::isfinite(condition) || condition > 1e9)
        throw std::invalid_argument("Neighborhood does not determine a stable jet");
    const Eigen::Vector3d unit = (hint / hint.cwiseAbs().maxCoeff()).normalized();
    auto xyz = [](const auto& u) { return Eigen::Vector3d(u.x(),u.y(),u.z()); };
    if (std::abs(unit.dot(xyz(form.normal_direction()))) < 1e-8)
        throw std::invalid_argument("Orientation normal is tangent to the fitted surface");
    form.comply_wrt_given_normal(K::Vector_3(unit.x(),unit.y(),unit.z()));
    Eigen::Vector3d origin = center + scale*xyz(form.origin());
    compas::RowMatrixXd frame(3,3);
    frame.row(0) = xyz(form.maximal_principal_direction());
    frame.row(1) = xyz(form.minimal_principal_direction());
    frame.row(2) = xyz(form.normal_direction());
    Eigen::VectorXd coefficients(form.coefficients().size());
    for (Eigen::Index i=0;i<coefficients.size();++i) {
        // 二、三、四阶系数分别具有 1/L、1/L²、1/L³ 量纲。
        coefficients[i] = form.coefficients()[i];
        const int power = i<2 ? 1 : (i<6 ? 2 : 3);
        for (int j=0; j<power; ++j) coefficients[i] /= scale;
    }
    if (!origin.allFinite() || !frame.allFinite() || !coefficients.allFinite())
        throw std::runtime_error("CGAL returned nonfinite surface differential values");
    return std::make_tuple(origin,frame,coefficients,condition);
}
}

NB_MODULE(_surface_jet,m) { m.def("fit",&fit); }
