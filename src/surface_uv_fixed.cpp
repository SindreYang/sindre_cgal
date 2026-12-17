// 原生固定圆/方边界的运行时选择，不重复实例化四种几何求解器。
#include "surface_uv_extra.h"
#include <CGAL/Surface_mesh_parameterization/Barycentric_mapping_parameterizer_3.h>
#include <CGAL/Surface_mesh_parameterization/Circular_border_parameterizer_3.h>
#include <CGAL/Surface_mesh_parameterization/Discrete_authalic_parameterizer_3.h>
#include <CGAL/Surface_mesh_parameterization/Discrete_conformal_map_parameterizer_3.h>
#include <CGAL/Surface_mesh_parameterization/Mean_value_coordinates_parameterizer_3.h>
#include <CGAL/Surface_mesh_parameterization/Square_border_parameterizer_3.h>
#include <CGAL/Surface_mesh_parameterization/parameterize.h>
#include <algorithm>
#include <numeric>
#include <set>

namespace surface_uv {
namespace {
enum class Border { CircleLength,CircleUniform,SquareLength,SquareUniform };

Border parse_border(const std::string& mode)
{
    if (mode=="circle_arc_length") return Border::CircleLength;
    if (mode=="circle_uniform") return Border::CircleUniform;
    if (mode=="square_arc_length") return Border::SquareLength;
    if (mode=="square_uniform") return Border::SquareUniform;
    throw std::invalid_argument("Unknown fixed boundary mode");
}

// 只在 CGAL 原生边界对象之间转发。固定边界求解矩阵仍由各原生算法生成。
struct Fixed_border {
    Border mode=Border::CircleLength;
    Corners corners{-1,-1,-1,-1};

    bool is_border_convex() const { return true; }

    template<class VUV,class VIndex,class VFlag>
    SMP::Error_code parameterize(const Mesh& mesh,Halfedge h,VUV uv,VIndex index,VFlag flags)
    {
        if (mode==Border::CircleLength)
            return SMP::Circular_border_arc_length_parameterizer_3<Mesh>{}.parameterize(mesh,h,uv,index,flags);
        if (mode==Border::CircleUniform)
            return SMP::Circular_border_uniform_parameterizer_3<Mesh>{}.parameterize(mesh,h,uv,index,flags);
        const auto square=[&](auto border) { return border.parameterize(mesh,h,uv,index,flags); };
        const auto select=[&](auto make) {
            return corners[0]<0 ? square(make()) :
                square(make(Vertex(corners[0]),Vertex(corners[1]),Vertex(corners[2]),Vertex(corners[3])));
        };
        if (mode==Border::SquareLength) {
            return select([](auto... ids) { return SMP::Square_border_arc_length_parameterizer_3<Mesh>(ids...); });
        }
        return select([](auto... ids) { return SMP::Square_border_uniform_parameterizer_3<Mesh>(ids...); });
    }
};

void prepare_square(const Mesh& mesh,Halfedge& border,const Fixed_border& rule)
{
    std::vector<Halfedge> cycle;
    for (auto h:CGAL::halfedges_around_face(border,mesh)) cycle.push_back(h);
    if (cycle.size()<4) throw std::invalid_argument("A square boundary requires at least four vertices");

    if (rule.corners[0]>=0) {
        std::array<std::size_t,4> slots;
        for (std::size_t k=0;k<slots.size();++k) {
            const auto found=std::find_if(cycle.begin(),cycle.end(),[&](auto h) {
                return rule.corners[k]>=0 && mesh.source(h).idx()==static_cast<std::size_t>(rule.corners[k]);
            });
            if (found==cycle.end()) throw std::invalid_argument("Every square corner must be on the selected boundary");
            slots[k]=found-cycle.begin();
        }
        const auto offset=[&](auto i) { return (slots[i]+cycle.size()-slots[0])%cycle.size(); };
        const auto a=offset(1), b=offset(2), c=offset(3);
        if (!(0<a && a<b && b<c) && !(0<c && c<b && b<a))
            throw std::invalid_argument("Square corners must be distinct and in cyclic order");
        // CGAL 从代表半边开始选第一个标记作为原点；显式把代表移到指定首点。
        border=cycle[slots[0]];
        return;
    }
    if (rule.corners!=Corners{-1,-1,-1,-1})
        throw std::invalid_argument("Invalid square corner selectors");

    // 只检查 CGAL 自动方边的吸附角有四个不同点，避免极短边导致角点合并。
    std::vector<double> lengths;
    lengths.reserve(cycle.size());
    for (auto h:cycle) {
        const double q=CGAL::squared_distance(mesh.point(mesh.source(h)),mesh.point(mesh.target(h)));
        lengths.push_back(rule.mode==Border::SquareLength ? std::sqrt(q) : 1.);
    }
    const double total=std::accumulate(lengths.begin(),lengths.end(),0.);
    if (!(total>0.) || !std::isfinite(total))
        throw std::invalid_argument("Square boundary length must be finite and positive");
    std::vector<double> offsets;
    offsets.reserve(lengths.size());
    for (double length=0.;auto delta:lengths) {
        offsets.push_back(4.*length/total);
        length+=delta;
    }
    std::set<std::size_t> used{0};
    for (double corner:{1.,2.,3.}) {
        auto it=std::min_element(offsets.begin(),offsets.end(),[&](double a,double b) {
            return std::abs(a-corner)<std::abs(b-corner);
        });
        const auto slot=static_cast<std::size_t>(it-offsets.begin());
        if (!used.insert(slot).second)
            throw std::invalid_argument("Automatic square corners coincide; provide corners explicitly");
        *it=corner;
    }
}
}

SMP::Error_code fixed_uv(Mesh& mesh,Halfedge& border,UVMap uv,const std::string& method,
                         const std::string& mode,const Corners& corners)
{
    const Fixed_border boundary{parse_border(mode),corners};
    if (boundary.mode==Border::SquareLength || boundary.mode==Border::SquareUniform)
        prepare_square(mesh,border,boundary);
    else if (corners!=Corners{-1,-1,-1,-1})
        throw std::invalid_argument("Square corners are only supported for a square boundary");

    if (method=="mean_value")
        return SMP::parameterize(mesh,SMP::Mean_value_coordinates_parameterizer_3<Mesh,Fixed_border>{boundary},border,uv);
    if (method=="tutte")
        return SMP::parameterize(mesh,SMP::Barycentric_mapping_parameterizer_3<Mesh,Fixed_border>{boundary},border,uv);
    if (method=="authalic")
        return SMP::parameterize(mesh,SMP::Discrete_authalic_parameterizer_3<Mesh,Fixed_border>{boundary},border,uv);
    if (method=="conformal")
        return SMP::parameterize(mesh,SMP::Discrete_conformal_map_parameterizer_3<Mesh,Fixed_border>{boundary},border,uv);
    throw std::invalid_argument("Unsupported fixed-border parameterization method");
}
}
