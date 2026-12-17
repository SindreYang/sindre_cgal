// CGAL 原生 Minkowski 凸分解策略。两输入可分别选算法，保持原高级卷积默认。
#include "planar_region.h"
#include "types_std.h"
#include <CGAL/Polygon_convex_decomposition_2.h>
#include <CGAL/Polygon_nop_decomposition_2.h>
#include <CGAL/Polygon_triangulation_decomposition_2.h>
#include <CGAL/Polygon_vertical_decomposition_2.h>
#include <CGAL/Small_side_angle_bisector_decomposition_2.h>
#include <CGAL/minkowski_sum_2.h>
#include <array>

namespace {
using namespace planar;

struct NativeDecomposition {
    using Kernel=planar::Kernel;
    using Polygon_2=planar::Ring;
    using Polygon_with_holes_2=planar::Region;
    int mode;

    void validate(const Region& poly) const
    {
        if (mode<0 || mode>6) throw std::invalid_argument("Unknown native Minkowski decomposition strategy");
        if (poly.number_of_holes()!=0 && mode<5)
            throw std::invalid_argument("Only vertical and triangulation Minkowski strategies support holes");
        if (mode==0 && !poly.outer_boundary().is_convex())
            throw std::invalid_argument("Minkowski nop requires a convex polygon");
    }

    template<class Out>
    Out operator()(const Ring& p,Out out) const
    {
        switch (mode) {
        case 0: return CGAL::Polygon_nop_decomposition_2<Kernel>{}(p,out);
        case 1: return CGAL::Optimal_convex_decomposition_2<Kernel>{}(p,out);
        case 2: return CGAL::Hertel_Mehlhorn_convex_decomposition_2<Kernel>{}(p,out);
        case 3: return CGAL::Greene_convex_decomposition_2<Kernel>{}(p,out);
        case 4: return CGAL::Small_side_angle_bisector_decomposition_2<Kernel>{}(p,out);
        case 5: return CGAL::Polygon_vertical_decomposition_2<Kernel>{}(p,out);
        case 6: return CGAL::Polygon_triangulation_decomposition_2<Kernel>{}(p,out);
        default: throw std::invalid_argument("Unknown native Minkowski decomposition strategy");
        }
    }

    template<class Out>
    Out operator()(const Region& p,Out out) const
    {
        if (p.number_of_holes()==0) return (*this)(p.outer_boundary(),out);
        if (mode==5) return CGAL::Polygon_vertical_decomposition_2<Kernel>{}(p,out);
        if (mode==6) return CGAL::Polygon_triangulation_decomposition_2<Kernel>{}(p,out);
        throw std::invalid_argument("Selected decomposition does not support polygon holes");
    }
};

RegionSetRows decomposed_sum(const RegionRows& a,const RegionRows& b,int first,int second)
{
    const auto lhs=read_region(a),rhs=read_region(b);
    const NativeDecomposition sa{first},sb{second};
    sa.validate(lhs);
    sb.validate(rhs);
    const CGAL::Minkowski_sum_by_decomposition_2<NativeDecomposition,NativeDecomposition,Ring::Container>
        algorithm(sa,sb);
    return write_regions(std::array{algorithm(lhs,rhs)});
}
} // namespace

NB_MODULE(_minkowski_decomposition_2,m)
{
    m.def("sum",&decomposed_sum,"left"_a,"right"_a,"left_strategy"_a,"right_strategy"_a,
        nb::call_guard<nb::gil_scoped_release>());
}
