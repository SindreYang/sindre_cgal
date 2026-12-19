// 额外 UV 模式的入口、数值守卫和集成注册。
#pragma once

#include "surface_uv_contract.h"
#include <cmath>
#include <string>

namespace surface_uv {
using Corners = std::array<int,4>;
using Anchor = std::array<int,2>;

inline void require_finite_edge_area(const Mesh& mesh,const char* topology_name)
{
    for (const auto edge:mesh.edges()) {
        const auto h=mesh.halfedge(edge);
        const auto q=CGAL::squared_distance(mesh.point(mesh.source(h)),mesh.point(mesh.target(h)));
        if (!(q>0.) || !std::isfinite(q))
            throw std::invalid_argument(std::string(topology_name)+" requires representable positive squared edge lengths");
    }
    for (const auto face:mesh.faces()) {
        const auto h=mesh.halfedge(face);
        const auto q=CGAL::squared_area(mesh.point(mesh.source(h)),mesh.point(mesh.target(h)),
                                        mesh.point(mesh.target(mesh.next(h))));
        if (!(q>0.) || !std::isfinite(q))
            throw std::invalid_argument(std::string(topology_name)+" requires representable positive squared face areas");
    }
}

SMP::Error_code fixed_uv(Mesh& mesh,Halfedge& border,UVMap uv,const std::string& method,
                         const std::string& mode,const Corners& corners);
bool native_injective(const Mesh& mesh,Halfedge border,const UVMap& uv);

void bind_uv_seams(nb::module_&);
void bind_uv_orbifold(nb::module_&);
void bind_uv_iterative_authalic(nb::module_&);
void bind_uv_diagnostics(nb::module_&);
}
