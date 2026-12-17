// 规则网格种子追踪：默认保留 CGAL RK2；其余流线模式独立编译。
#include "streamline_fields.h"
#include <CGAL/Simple_cartesian.h>

void bind_streamline_modes(nb::module_&);

namespace {
using Field=streamline::Grid_field<CGAL::Simple_cartesian<double>>;
using Point=Field::Point_2;

auto trace(streamline::Rows samples,int nx,streamline::Rows seeds,const Eigen::Vector2d& origin,
           const Eigen::Vector2d& spacing,double step,int steps,int direction,int method)
{
    const Eigen::Vector2d extent=streamline::grid_extent(samples,nx,origin,spacing,step);
    const Eigen::Vector2d upper=origin+extent;
    const Field field(samples,nx,extent,step);
    return streamline::trace_batch(field,seeds,step,steps,direction,method,[&](const Eigen::Vector2d& world) {
        if ((world.array()<origin.array()).any() || (world.array()>upper.array()).any())
            throw std::invalid_argument("A seed lies outside the closed field domain");
        const Eigen::Vector2d local=(world-origin).cwiseMax(0.).cwiseMin(extent);
        return Point(local.x(),local.y());
    },[&](const Point& local) {return Point(origin.x()+local.x(),origin.y()+local.y());});
}
}

NB_MODULE(_streamline_tracing,m)
{
    m.def("trace",&trace,"field"_a,"nx"_a,"seeds"_a,"origin"_a,"spacing"_a,
          "step"_a,"max_steps"_a,"direction"_a,"method"_a=0);
    bind_streamline_modes(m);
}
