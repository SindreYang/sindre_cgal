// 单独编译 Jet/Eigen SVD，避免与两个建面模板叠在同一翻译单元。
#include <Eigen/Dense>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Scale_space_reconstruction_3/Jet_smoother.h>

#include <vector>

namespace compas {

using Kernel = CGAL::Exact_predicates_inexact_constructions_kernel;
using Point = Kernel::Point_3;

void smooth_scale_space_jet(std::vector<Point>::iterator first,
                            std::vector<Point>::iterator last,
                            unsigned int neighbors)
{
    CGAL::Scale_space_reconstruction_3::Jet_smoother<Kernel, CGAL::Sequential_tag> smoother(neighbors);
    smoother(first, last);
}

} // namespace compas
