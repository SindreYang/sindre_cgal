// 立方体周期域三维原生 Delaunay 四面体。
#include "periodic_delaunay.h"
#include <CGAL/Periodic_3_Delaunay_triangulation_3.h>
#include <CGAL/Periodic_3_Delaunay_triangulation_traits_3.h>

namespace {
using namespace periodic;
using Tri=CGAL::Periodic_3_Delaunay_triangulation_3<CGAL::Periodic_3_Delaunay_triangulation_traits_3<K>>;
auto triangulate(const Matrix& points,const Matrix& origin,double period)
{
    const auto [p,ids]=read<3,K::Point_3,K::Less_xyz_3>(points,origin,period);
    Tri d;
    d.insert(p.begin(),p.end());
    if (!d.is_valid() || d.number_of_vertices()!=p.size())
        throw std::runtime_error("Invalid periodic triangulation or lost input vertices");
    return write<3>(d.periodic_tetrahedra_begin(Tri::UNIQUE),d.periodic_tetrahedra_end(Tri::UNIQUE),
                    ids,d.number_of_cells());
}
}

NB_MODULE(_periodic_delaunay_3,m)
{
    m.def("triangulate",&triangulate,"points"_a,"origin"_a,"period"_a,nb::call_guard<nb::gil_scoped_release>());
}
