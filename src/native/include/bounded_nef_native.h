// 标准核持久 Nef 的输入、公用原生类型与计算边界。
#pragma once
#include "nef_geometry_contract.h"
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Nef_3/SNC_indexed_items.h>
#include <CGAL/Nef_polyhedron_3.h>

namespace bounded_nef_native {
using K=CGAL::Exact_predicates_exact_constructions_kernel;
using Nef=CGAL::Nef_polyhedron_3<K,CGAL::SNC_indexed_items>;
using Point=K::Point_3;
using Points=std::vector<Point>;
using ExactMesh=CGAL::Surface_mesh<Point>;
using nef_geometry::VRef;
using nef_geometry::FRef;
using nef_geometry::Nef_mesh;
namespace PMP=CGAL::Polygon_mesh_processing;

inline Point point(double x,double y,double z) { return {x,y,z}; }

inline Points read_points(VRef v)
{
    Points p;
    p.reserve(v.rows());
    for (Eigen::Index i=0;i<v.rows();++i) p.emplace_back(v(i,0),v(i,1),v(i,2));
    return p;
}

inline bool bounded(const Nef& n)
{
    return n.volumes_begin()!=n.volumes_end() && !n.volumes_begin()->mark();
}

inline bool valid_nef(const Nef& n)
{
    Nef view(n);
    return view.is_valid();
}

inline bool has_selected_volume(const Nef& n)
{
    for (auto vol=n.volumes_begin();vol!=n.volumes_end();++vol) if (vol->mark()) return true;
    return false;
}

Nef from_mesh(VRef,FRef,bool);
Nef from_points(VRef);
Nef from_segment(VRef);
Nef from_facet(VRef);
Nef_mesh to_mesh(const Nef&,bool);
Nef minkowski(const Nef&,const Nef&);
}
