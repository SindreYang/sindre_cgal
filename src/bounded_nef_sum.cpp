// CGAL 复杂有界 Minkowski 和独立实例化，检查原生输入能力限制。
#include "bounded_nef_native.h"
#include <CGAL/Polygon_2.h>
#include <CGAL/minkowski_sum_3.h>
#include <array>
#include <map>

namespace bounded_nef_native {
namespace {
std::array<K::FT,4> plane_key(const K::Plane_3& p)
{
    const auto pivot=p.a()!=0 ? p.a() : p.b()!=0 ? p.b() : p.c();
    if (pivot==0) throw std::runtime_error("Invalid Nef plane normal");
    return {p.a()/pivot,p.b()/pivot,p.c()/pivot,p.d()/pivot};
}

void check_convex_facet(Nef::Halffacet_const_handle f)
{
    const auto begin=f->facet_cycles_begin(),end=f->facet_cycles_end();
    if (begin==end || !begin.is_shalfedge())
        throw std::invalid_argument("Minkowski lower-dimensional facets need an outer polygon");
    auto after=begin;
    if (++after!=end) throw std::invalid_argument("Minkowski lower-dimensional facets with holes are unsupported");
    Nef::SHalfedge_around_facet_const_circulator h(begin),stop(h);
    CGAL::Polygon_2<K> ring;
    do {
        ring.push_back(f->plane().to_2d(h->source()->source()->point()));
    } while (++h!=stop);
    if (ring.size()<3 || !ring.is_simple() || !ring.is_convex())
        throw std::invalid_argument("Minkowski lower-dimensional facets must be simple and convex");
}

void check_minkowski_input(const Nef& n)
{
    if (!bounded(n) || n.is_empty() || !valid_nef(n))
        throw std::invalid_argument("Minkowski requires nonempty valid bounded Nef operands");
    std::map<std::array<K::FT,4>,bool> plane_marks;
    for (auto f=n.halffacets_begin();f!=n.halffacets_end();++f) {
        if (f->incident_volume()->mark() || f->twin()->incident_volume()->mark()) {
            const auto [entry,inserted]=plane_marks.try_emplace(plane_key(f->plane()),f->mark());
            if (!inserted && entry->second!=f->mark())
                throw std::invalid_argument("Minkowski requires uniform marks on coplanar solid facets");
        } else if (f->mark()) {
            check_convex_facet(f);
        }
    }
}

}
Nef minkowski(const Nef& nef_,const Nef& other)
{
    check_minkowski_input(nef_);
    check_minkowski_input(other);
    if (!has_selected_volume(nef_) && !has_selected_volume(other))
        throw std::invalid_argument("Minkowski requires at least one operand with a selected three-dimensional volume");
    // CGAL 分解时会修改参数；给它两个只在本函数内写入的 COW 副本。
    Nef a(nef_),b(other);
    Nef n=CGAL::minkowski_sum_3(a,b);
    if (n.is_empty() || !bounded(n) || !valid_nef(n) || !has_selected_volume(n))
        throw std::runtime_error("CGAL produced no valid bounded Minkowski sum");
    return n;
}
}
