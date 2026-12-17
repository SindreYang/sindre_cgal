// 将原生二次型输出转换回世界坐标，再检查所有输入点处于包围域。
#pragma once
#include "compas.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace enclosing_ellipse {
using D=compas::RowMatrixXd;
using V=Eigen::VectorXd;
using A=Eigen::Ref<const D>;
struct Frame {
    V origin;
    double scale;
    D points;
    explicit Frame(A xyz)
    {
        if (xyz.rows()<=xyz.cols() || !xyz.allFinite() || (xyz.cwiseAbs().array()>1e100).any())
            throw std::invalid_argument("An enclosing ellipse needs enough finite, representable points");
        const V low=xyz.colwise().minCoeff().transpose(),high=xyz.colwise().maxCoeff().transpose();
        origin=(low+high)*.5;
        scale=(high-low).maxCoeff();
        if (!(scale>=1e-100)) throw std::invalid_argument("The enclosing ellipse is degenerate or too small");
        points=(xyz.rowwise()-origin.transpose())/scale;
    }
};

std::tuple<V,D> normalize(const Frame& frame,D matrix,V linear,double constant)
{
    if (!matrix.allFinite() || !linear.allFinite() || !std::isfinite(constant))
        throw std::runtime_error("Native conic coefficients are not finite");
    matrix=(matrix+matrix.transpose()).eval()*.5;
    if (matrix.trace()<0.) {
        matrix=-matrix;linear=-linear;constant=-constant;
    }
    Eigen::LLT<D> factor(matrix);
    if (factor.info()!=Eigen::Success) throw std::runtime_error("Native ellipse is not full-dimensional");
    const V center=factor.solve(-.5*linear);
    const double power=-constant-.5*center.dot(linear);
    if (!(power>0.) || !std::isfinite(power))
        throw std::runtime_error("Native ellipse has invalid scale");
    matrix/=power;
    double worst=1.;
    for (Eigen::Index i=0;i<frame.points.rows();++i) {
        const V offset=frame.points.row(i).transpose()-center;
        const auto v=offset.dot(matrix*offset);
        if (!std::isfinite(v) || v>1.+1e-7)
            throw std::runtime_error("Native ellipse does not enclose the points after float64 conversion");
        worst=(std::max)(worst,v);
    }
    const V world_center=frame.origin+frame.scale*center;
    matrix/=worst*(frame.scale*frame.scale);
    if (!world_center.allFinite() || !matrix.allFinite())
        throw std::runtime_error("Native ellipse cannot be exported in world units");
    return {world_center,std::move(matrix)};
}
}
