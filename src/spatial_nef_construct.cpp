// 扩展核 Nef 的面片、曲线和三角壳构造。
#include "spatial_nef_native.h"
#include <algorithm>

namespace spatial_nef_native {
Nef from_mesh(VRef v,FRef f,bool open_surface)
{
    const auto groups=nef_geometry::face_components(v,f,!open_surface);
    Nef result(Nef::EMPTY);
    for (const auto& group:groups) {
        auto mesh=nef_geometry::exact_component<Kernel>(v,f,group,point);
        Nef part(mesh);
        if (!valid_nef(part) || !bounded_selection(part) || part.is_empty())
            throw std::runtime_error("CGAL could not construct a valid finite Nef component");
        if (open_surface) result=result+part;
        else result=result^part;
    }
    if (!open_surface) result=result.regularization();
    if (!valid_nef(result) || result.is_empty())
        throw std::runtime_error("Nef mesh construction produced no valid geometry");
    return result;
}

Nef from_polygon(VRef v)
{
    nef_geometry::validate_polygon(v,false);
    // 扩展核的 vertex-cycle 构造清空 SNC，却没有初始化无穷盒；其结果
    // 不是使用扩展核的有效有限集合。原生 PolygonMesh 构造会初始化无穷
    // 盒，并保留单个开放面（含凹角），不需要挤出、封口或舍入三角化。
    using Mesh=CGAL::Surface_mesh<Point>;
    Mesh sheet;
    std::vector<Mesh::Vertex_index> ring;
    ring.reserve(v.rows());
    for (const auto& p:input_points(v)) ring.push_back(sheet.add_vertex(p));
    if (sheet.add_face(ring)==Mesh::null_face())
        throw std::runtime_error("CGAL rejected a validated planar polygon face");
    Nef n(sheet);
    // 开放有限面不分割三维环境；扩展核只应有无穷盒外与普通外部两卷。
    if (n.is_empty() || !valid_nef(n) || !bounded_selection(n) || n.number_of_volumes()!=2)
        throw std::runtime_error("CGAL could not construct a valid finite Nef polygon");
    return n;
}

Nef from_points(VRef v)
{
    nef_geometry::validate_points(v,0);
    if (!v.rows()) return Nef(Nef::EMPTY);
    auto points=input_points(v);
    std::sort(points.begin(),points.end());
    points.erase(std::unique(points.begin(),points.end()),points.end());
    return Nef(points.begin(),points.end(),Nef::Points_tag{});
}

Nef from_segment(VRef v)
{
    nef_geometry::validate_points(v,2);
    if (v.rows()!=2) throw std::invalid_argument("Nef segment requires exactly two endpoints");
    const auto vertices=input_points(v);
    if (vertices[0]==vertices[1]) throw std::invalid_argument("Nef segment endpoints must be distinct");
    return Nef(Kernel::Segment_3(vertices[0],vertices[1]));
}

Nef from_polylines(VRef v,const Eigen::VectorXi& offsets)
{
    nef_geometry::validate_polylines(v,offsets);
    const auto p=input_points(v);
    using Iter=PointRange::const_iterator;
    std::vector<std::pair<Iter,Iter>> ranges;
    for (Eigen::Index i=1;i<offsets.size();++i)
        ranges.emplace_back(p.begin()+offsets(i-1),p.begin()+offsets(i));
    Nef n(ranges.begin(),ranges.end(),Nef::Polylines_tag{});
    if (!valid_nef(n)) throw std::runtime_error("CGAL could not construct a valid Nef polyline set");
    return n;
}

}
