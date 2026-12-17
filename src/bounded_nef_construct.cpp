// 标准核 Nef 原生三角壳和有界低维点、线、面构造。
#include "bounded_nef_native.h"
#include <algorithm>

namespace bounded_nef_native {
Nef from_mesh(VRef v,FRef f,bool surface)
{
    const auto groups=nef_geometry::face_components(v,f,!surface);
    Nef result(Nef::EMPTY);
    for (const auto& group:groups) {
        const auto mesh=nef_geometry::exact_component<K>(v,f,group,point);
        Nef part(mesh);
        if (!bounded(part) || part.is_empty() || !valid_nef(part))
            throw std::runtime_error("Failed to form a valid bounded Nef mesh component");
        if (surface) result=result+part;
        else result=result^part;
    }
    if (!surface) result=result.regularization();
    if (result.is_empty() || !valid_nef(result))
        throw std::runtime_error("CGAL could not construct a valid bounded Nef mesh");
    return result;
}

Nef from_points(VRef v)
{
    nef_geometry::validate_points(v,0);
    if (!v.rows()) return Nef(Nef::EMPTY);
    auto points=read_points(v);
    std::sort(points.begin(),points.end());
    points.erase(std::unique(points.begin(),points.end()),points.end());
    return Nef(points.begin(),points.end(),Nef::Points_tag{});
}

Nef from_segment(VRef v)
{
    nef_geometry::validate_points(v,2);
    if (v.rows()!=2) throw std::invalid_argument("A bounded segment requires two endpoints");
    const auto p=read_points(v);
    if (p[0]==p[1]) throw std::invalid_argument("A bounded segment requires distinct endpoints");
    return Nef(K::Segment_3(p[0],p[1]));
}

Nef from_facet(VRef v)
{
    nef_geometry::validate_polygon(v,true);
    const auto p=read_points(v);
    Nef n(p.begin(),p.end());
    if (n.is_empty() || !bounded(n) || !valid_nef(n))
        throw std::runtime_error("CGAL returned an invalid bounded facet");
    return n;
}

}
