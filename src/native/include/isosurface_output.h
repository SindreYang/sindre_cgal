#pragma once
#include "compas.h"
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <array>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace isosurface_output {
template<class Point>
std::pair<compas::RowMatrixXd,compas::RowMatrixXi> format(
    const std::vector<Point>& vertices,const std::vector<std::vector<std::size_t>>& faces,
    int method,bool quads,bool native_triangulation)
{
    const int width=quads?4:3;
    if (vertices.size() > (std::numeric_limits<int>::max)())
        throw std::overflow_error("Too many isosurface vertices for int32 indices");
    compas::RowMatrixXd V(vertices.size(),3);
    const std::size_t multiplier=method==2 && !quads && !native_triangulation?2:1;
    if (faces.size()>std::size_t((std::numeric_limits<int>::max)())/multiplier)
        throw std::overflow_error("Too many isosurface faces for int32 indices");
    const auto output_count=faces.size()*multiplier;
    compas::RowMatrixXi F(output_count,width);
    for (std::size_t i=0; i<vertices.size(); ++i)
        V.row(i) << vertices[i].x(), vertices[i].y(), vertices[i].z();
    if (!V.allFinite())
        throw std::runtime_error("CGAL produced nonfinite isosurface coordinates");
    using Predicate = CGAL::Exact_predicates_inexact_constructions_kernel;
    const Predicate::Collinear_3 collinear{};
    auto point = [&](std::size_t i) { return Predicate::Point_3(V(i,0),V(i,1),V(i,2)); };
    for (std::size_t i=0; i<faces.size(); ++i) {
        const int native_width = method==2 && !native_triangulation ? 4 : 3;
        if (faces[i].size() != static_cast<std::size_t>(native_width))
            throw std::runtime_error("CGAL produced an unexpected polygon size");
        std::array<int,4> ids{};
        for (int j=0; j<native_width; ++j) {
            if (faces[i][j] >= vertices.size())
                throw std::runtime_error("CGAL produced an invalid isosurface index");
            ids[j] = static_cast<int>(faces[i][j]);
        }
        auto nondegenerate = [&](int a,int b,int c) {
            return !collinear(point(ids[a]),point(ids[b]),point(ids[c]));
        };
        if (method == 2 && !quads && !native_triangulation) {
            // CGAL 的 DC 内置三角化可在平面上生成退化的中心扇形。
            // 保留原四边形顶点和绕序，选择可用的对角线，不引入新顶点。
            const bool ac = nondegenerate(0,1,2) && nondegenerate(0,2,3);
            const bool bd = nondegenerate(0,1,3) && nondegenerate(1,2,3);
            if (!ac && !bd)
                throw std::runtime_error("Degenerate polygon; try a different method or isovalue");
            const double ac_length = (V.row(ids[0])-V.row(ids[2])).stableNorm();
            const double bd_length = (V.row(ids[1])-V.row(ids[3])).stableNorm();
            if (ac && (!bd || ac_length <= bd_length)) {
                F.row(2*i) << ids[0],ids[1],ids[2];
                F.row(2*i+1) << ids[0],ids[2],ids[3];
            } else {
                F.row(2*i) << ids[0],ids[1],ids[3];
                F.row(2*i+1) << ids[1],ids[2],ids[3];
            }
        } else {
            for (int j=0; j<width; ++j) {
                if (!nondegenerate(j,(j+1)%width,(j+2)%width))
                    throw std::runtime_error("Degenerate polygon; try a different method or isovalue");
                F(i,j) = ids[j];
            }
        }
    }
    return {std::move(V),std::move(F)};
}
} // namespace isosurface_output
