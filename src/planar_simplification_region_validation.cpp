// 使用既有原生带孔区域校验，禁止简化前后把孔误作独立外环。
#include "planar_region.h"

void validate_planar_simplification_region(const compas::RowMatrixXd& points,const Eigen::VectorXi& offsets)
{
    planar::RegionRows rings;
    rings.reserve(offsets.size()-1);
    for (Eigen::Index i=1;i<offsets.size();++i)
        rings.emplace_back(points.middleRows(offsets[i-1],offsets[i]-offsets[i-1]));
    static_cast<void>(planar::read_region(rings));
}
