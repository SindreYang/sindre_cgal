// 正方形周期域二维原生 Delaunay 剖分。
#include "periodic_delaunay.h"
#include <CGAL/Periodic_2_Delaunay_triangulation_2.h>
#include <CGAL/Periodic_2_Delaunay_triangulation_traits_2.h>

namespace {
using namespace periodic;
using Tri=CGAL::Periodic_2_Delaunay_triangulation_2<CGAL::Periodic_2_Delaunay_triangulation_traits_2<K>>;
auto triangulate(const Matrix& points,const Matrix& origin,double period)
{
    const auto [p,ids]=read<2,K::Point_2,K::Less_xy_2>(points,origin,period);
    Tri d;
    d.insert(p.begin(),p.end());
    if (!d.is_valid() || d.number_of_vertices()!=p.size())
        throw std::runtime_error("Invalid periodic triangulation or lost input vertices");
    return write<2>(d.periodic_triangles_begin(Tri::UNIQUE),d.periodic_triangles_end(Tri::UNIQUE),
                    ids,d.number_of_faces());
}
}

NB_MODULE(_periodic_delaunay_2,m)
{
    m.def("triangulate",&triangulate,"points"_a,"origin"_a,"period"_a,nb::call_guard<nb::gil_scoped_release>());
}
