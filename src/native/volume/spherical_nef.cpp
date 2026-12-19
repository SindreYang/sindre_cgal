// 持久球面 Nef 集合。仅使用精确齐次整数、原生球图叠置与点定位。
#include "compas.h"

#include <CGAL/Exact_integer.h>
#include <CGAL/Homogeneous.h>
#include <CGAL/Nef_polyhedron_S2.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/vector.h>
#include <algorithm>
#include <array>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {
using Z = CGAL::Exact_integer;
using Nef = CGAL::Nef_polyhedron_S2<CGAL::Homogeneous<Z>>;
using Map = Nef::Sphere_map;
using Overlayer = CGAL::SM_overlayer<CGAL::SM_decorator<Map>>;
using P = Nef::Sphere_point;
using Circle = Nef::Sphere_circle;
using Arc = Nef::Sphere_segment;
using VH = Nef::SVertex_const_handle;
using EH = Nef::SHalfedge_const_handle;
using LH = Nef::SHalfloop_const_handle;
using FH = Nef::SFace_const_handle;
using XYZ = std::array<Z, 3>;
using Encoded = std::array<std::string, 3>;
using EncodedArc = std::array<Encoded, 2>;

Z parse_integer(const std::string& raw)
{
    if (raw.empty() || raw.size() > 1250)
        throw std::invalid_argument("Expected a bounded decimal homogeneous integer");
    const bool negative = raw.front() == '-';
    if (negative && raw.size() == 1)
        throw std::invalid_argument("Invalid homogeneous integer");
    Z value(0);
    for (std::size_t i = negative ? 1 : 0; i < raw.size(); ++i) {
        if (raw[i] < '0' || raw[i] > '9')
            throw std::invalid_argument("Invalid homogeneous integer");
        value *= 10;
        value += raw[i] - '0';
    }
    return negative ? Z(-value) : value;
}

XYZ exact_xyz(const Encoded& row)
{
    XYZ value{parse_integer(row[0]), parse_integer(row[1]), parse_integer(row[2])};
    if (value[0] == 0 && value[1] == 0 && value[2] == 0)
        throw std::invalid_argument("A spherical direction must be nonzero");
    return value;
}

P point(const Encoded& row)
{
    const auto r = exact_xyz(row);
    return P(r[0], r[1], r[2]);
}

Circle circle(const Encoded& row)
{
    const auto r = exact_xyz(row);
    return Circle(r[0], r[1], r[2]);
}

XYZ xyz(const P& p)
{
    if (p.hw() < 0) return {Z(-p.hx()), Z(-p.hy()), Z(-p.hz())};
    return {p.hx(), p.hy(), p.hz()};
}

std::string decimal(const Z& z)
{
    std::ostringstream out;
    out << z;
    return out.str();
}

nb::tuple encode(const XYZ& vector)
{
    return nb::make_tuple(decimal(vector[0]), decimal(vector[1]), decimal(vector[2]));
}

nb::tuple encode(const Circle& c)
{
    return encode(XYZ{c.a(), c.b(), c.c()});
}

Arc make_arc(const EncodedArc& e, const Encoded* normal)
{
    const auto a = point(e[0]);
    const auto b = point(e[1]);
    if (a == b)
        throw std::invalid_argument("A spherical arc needs distinct end directions");
    if (normal == nullptr) {
        if (a == b.antipode())
            throw std::invalid_argument("Antipodal endpoints need an explicit oriented normal");
        return Arc(a, b);
    }
    const auto c = circle(*normal);
    if (!c.has_on(a) || !c.has_on(b))
        throw std::invalid_argument("The oriented great circle must contain both arc endpoints");
    return Arc(a, b, c);
}

// 原生球弧相交判断避免接受自交轮廓；同圆时另外排查重叠或回折。
void validate_ring(const std::vector<Arc>& arcs)
{
    for (std::size_t i = 0; i < arcs.size(); ++i) {
        const auto& a = arcs[i];
        for (std::size_t j = i + 1; j < arcs.size(); ++j) {
            const auto& b = arcs[j];
            const auto allowed = [&](const P& p) {
                return (j == i + 1 && p == a.target())
                    || (i == 0 && j + 1 == arcs.size() && p == a.source());
            };
            const auto bad = [&](const P& p) {
                return a.has_on(p) && b.has_on(p) && !allowed(p);
            };
            const auto& c = a.sphere_circle();
            const auto& d = b.sphere_circle();
            if (CGAL::equal_as_sets(c, d)) {
                if (bad(a.source()) || bad(a.target()) || bad(b.source()) || bad(b.target()))
                    throw std::invalid_argument("Spherical boundary arcs overlap");
            } else {
                const auto p = CGAL::intersection(c, d);
                if (bad(p) || bad(p.antipode()))
                    throw std::invalid_argument("Spherical boundary arcs cross or touch away from adjacent endpoints");
            }
        }
    }
}

P arc_inside(const P& a, const P& b, const Circle& c)
{
    const Arc h(a, b, c);
    const auto u = xyz(a), v = xyz(b);
    if (h.is_halfcircle()) {
        const XYZ n{c.a(), c.b(), c.c()};
        return P(Z(n[1] * u[2] - n[2] * u[1]),
                 Z(n[2] * u[0] - n[0] * u[2]),
                 Z(n[0] * u[1] - n[1] * u[0]));
    }
    if (h.is_long()) return P(Z(-u[0] - v[0]), Z(-u[1] - v[1]), Z(-u[2] - v[2]));
    return P(Z(u[0] + v[0]), Z(u[1] + v[1]), Z(u[2] + v[2]));
}

class CellIndices {
    std::unordered_map<const void*, std::size_t> values_;
public:
    template<class It> CellIndices(It begin, It end)
    {
        for (; begin != end; ++begin) {
            const auto index = values_.size();
            values_.emplace(std::addressof(*begin), index);
        }
    }
    template<class Handle> std::size_t operator[](Handle handle) const
    {
        return values_.at(std::addressof(*handle));
    }
};

template<class It, class Handle>
std::size_t cell_index(It begin, It end, Handle handle)
{
    std::size_t index = 0;
    for (; begin != end; ++begin, ++index)
        if (Handle(begin) == handle) return index;
    throw std::runtime_error("Native spherical cell is not part of this set");
}

// CGAL 扫掠会添加分半球所用的桥接边。真实边按输入圆弧定向，未命中的边
// 两侧是同一区域；只沿这些人工邻接传播面标记，不自行重写球面扫掠。
Nef arc_arrangement(const std::vector<Arc>& arcs, bool closed, bool fill)
{
    if (arcs.empty()) return Nef(Nef::EMPTY);
    Map map;
    Overlayer overlay(&map);
    overlay.create_from_segments(arcs.begin(), arcs.end());

    using Face = Nef::SFace_handle;
    using Halfedge = Nef::SHalfedge_handle;
    using Vertex = Nef::SVertex_handle;
    const CellIndices fi(overlay.sfaces_begin(), overlay.sfaces_end());
    std::vector<int> marks(overlay.number_of_sfaces(), -1);
    std::vector<std::vector<std::size_t>> same(marks.size());
    std::vector<std::size_t> queue;

    const auto set_face = [&](std::size_t i, int mark) {
        if (marks[i] == mark) return;
        if (marks[i] >= 0)
            throw std::runtime_error("Oriented spherical contour produced inconsistent face marks");
        marks[i] = mark;
        queue.push_back(i);
    };
    for (Halfedge h = overlay.shalfedges_begin(); h != overlay.shalfedges_end(); ++(++h)) {
        const auto opposite = h->twin();
        h->mark() = opposite->mark() = h->mark() || opposite->mark();
        if (!fill) continue;
        const auto left = fi[h->incident_sface()];
        const auto right = fi[opposite->incident_sface()];
        if (!h->mark()) {
            same[left].push_back(right);
            same[right].push_back(left);
            continue;
        }
        if (h->source() == h->target())
            throw std::runtime_error("Unexpected unsplit loop in spherical contour");
        const auto m = arc_inside(h->source()->point(), h->target()->point(), h->circle());
        const auto arc = std::find_if(arcs.begin(), arcs.end(), [&](const Arc& a) {
            return CGAL::equal_as_sets(a.sphere_circle(), h->circle()) && a.has_in_relative_interior(m);
        });
        if (arc == arcs.end())
            throw std::runtime_error("Native boundary is not supported by any input arc");
        const bool forward = arc->sphere_circle() == h->circle();
        set_face(left, forward);
        set_face(right, !forward);
    }
    if (fill) {
        if (queue.empty())
            throw std::runtime_error("Native sphere map omitted the input contour");
        for (std::size_t cursor = 0; cursor < queue.size(); ++cursor) {
            const auto i = queue[cursor];
            for (const auto j : same[i]) set_face(j, marks[i]);
        }
    }
    for (Face f = overlay.sfaces_begin(); f != overlay.sfaces_end(); ++f) {
        const int mark = marks[fi[f]];
        if (fill && mark < 0)
            throw std::runtime_error("A spherical region has no oriented contour");
        f->mark() = fill && mark > 0;
    }
    for (Vertex v = overlay.svertices_begin(); v != overlay.svertices_end(); ++v) {
        if (v->mark()) {
            // 对开弧，排除端点，但保留落在另一条弧内部的相交点。
            v->mark() = closed || (!fill && std::any_of(arcs.begin(), arcs.end(), [&](const Arc& a) {
                return a.has_in_relative_interior(v->point());
            }));
        } else if (fill) {
            v->mark() = overlay.is_isolated(v) ? v->incident_sface()->mark()
                : overlay.first_out_edge(v)->incident_sface()->mark();
        }
    }
    for (Halfedge h = overlay.shalfedges_begin(); h != overlay.shalfedges_end(); ++(++h)) {
        const bool mark = h->mark() ? (!fill || closed) : h->incident_sface()->mark();
        h->mark() = h->twin()->mark() = mark;
    }
    overlay.simplify();
    return Nef(map);
}

// extract_boundary 在 6.2.1 仍引用不存在的 shalfoop 成员；extract_interior
// 不会给两侧循环和半边同步重标记。以原生布尔叠置简化完整重标记的映射。
Nef interior(const Nef& value)
{
    Map map(value.sphere_map());
    Overlayer overlay(&map);
    for (auto v = overlay.svertices_begin(); v != overlay.svertices_end(); ++v) v->mark() = false;
    for (auto h = overlay.shalfedges_begin(); h != overlay.shalfedges_end(); ++h) h->mark() = false;
    for (auto l = overlay.shalfloops_begin(); l != overlay.shalfloops_end(); ++l) l->mark() = false;
    return Nef(map).join(Nef(Nef::EMPTY));
}

Nef complement(const Nef& value)
{
    return Nef(Nef::COMPLETE).difference(value);
}

Nef closure(const Nef& value)
{
    return complement(interior(complement(value)));
}

class SphericalNef {
    Nef data_;
    explicit SphericalNef(Nef n) : data_(std::move(n)) {}

public:
    static SphericalNef content(bool complete)
    {
        return SphericalNef(Nef(complete ? Nef::COMPLETE : Nef::EMPTY));
    }

    static SphericalNef hemisphere(const Encoded& normal, bool closed)
    {
        return SphericalNef(Nef(circle(normal), closed ? Nef::INCLUDED : Nef::EXCLUDED));
    }

    static SphericalNef isolated(const Encoded& direction)
    {
        Map map;
        Overlayer overlay(&map);
        const auto vertex = overlay.new_svertex(point(direction));
        vertex->mark() = true;
        const auto face = overlay.new_sface();
        face->mark() = false;
        overlay.link_as_isolated_vertex(vertex, face);
        return SphericalNef(Nef(map));
    }

    static SphericalNef arrangement(const std::vector<EncodedArc>& edges,
                                     const std::vector<Encoded>& normals,
                                     bool closed, bool fill)
    {
        if ((!normals.empty() && normals.size() != edges.size()) || edges.size() > 4096)
            throw std::invalid_argument("Expected at most 4096 arcs with one normal per arc when specified");
        if (fill && edges.size() < 3)
            throw std::invalid_argument("A spherical polygon needs at least three arcs");
        std::vector<Arc> arcs;
        arcs.reserve(edges.size());
        for (std::size_t i = 0; i < edges.size(); ++i)
            arcs.push_back(make_arc(edges[i], normals.empty() ? nullptr : &normals[i]));
        if (fill) {
            for (std::size_t i = 0; i < arcs.size(); ++i)
                if (arcs[i].target() != arcs[(i + 1) % arcs.size()].source())
                    throw std::invalid_argument("Spherical contour is not one closed cycle");
            validate_ring(arcs);
        }
        return SphericalNef(arc_arrangement(arcs, closed, fill));
    }

    SphericalNef operation(const SphericalNef& other, int mode) const
    {
        if (mode == 0) return SphericalNef(data_.intersection(other.data_));
        if (mode == 1) return SphericalNef(data_.join(other.data_));
        if (mode == 2) return SphericalNef(data_.difference(other.data_));
        if (mode == 3) return SphericalNef(data_.symmetric_difference(other.data_));
        throw std::invalid_argument("Unknown spherical set operation");
    }

    SphericalNef transform(int mode) const
    {
        if (mode == 0) return SphericalNef(complement(data_));
        if (mode == 1) return SphericalNef(interior(data_));
        if (mode == 2) return SphericalNef(closure(data_));
        if (mode == 3) return SphericalNef(closure(data_).difference(interior(data_)));
        if (mode == 4) return SphericalNef(closure(interior(data_)));
        throw std::invalid_argument("Unknown spherical set transformation");
    }

    bool relation(const SphericalNef& other, int mode) const
    {
        if (mode == 0) return data_ == other.data_;
        if (mode == 1) return data_ <= other.data_;
        if (mode == 2) return data_ < other.data_;
        throw std::invalid_argument("Unknown spherical set relation");
    }

    bool is_empty() const { return data_.is_empty(); }
    bool is_sphere() const { return data_.is_sphere(); }

    std::vector<bool> contains(const std::vector<Encoded>& directions) const
    {
        std::vector<bool> result;
        result.reserve(directions.size());
        for (const auto& q : directions)
            result.push_back(data_.contains(data_.locate(point(q))));
        return result;
    }

    nb::tuple locate(const Encoded& direction) const
    {
        const auto hit = data_.locate(point(direction));
        VH v;
        EH h;
        LH l;
        FH f;
        if (CGAL::assign(v, hit))
            return nb::make_tuple("vertex", cell_index(data_.svertices_begin(), data_.svertices_end(), v), v->mark());
        if (CGAL::assign(h, hit))
            return nb::make_tuple("halfedge", cell_index(data_.shalfedges_begin(), data_.shalfedges_end(), h), h->mark());
        if (CGAL::assign(l, hit))
            return nb::make_tuple("halfloop", cell_index(data_.shalfloops_begin(), data_.shalfloops_end(), l), l->mark());
        if (CGAL::assign(f, hit))
            return nb::make_tuple("face", cell_index(data_.sfaces_begin(), data_.sfaces_end(), f), f->mark());
        throw std::runtime_error("Unrecognized native spherical cell");
    }

    nb::dict sphere_map() const
    {
        const CellIndices vi(data_.svertices_begin(), data_.svertices_end());
        const CellIndices ei(data_.shalfedges_begin(), data_.shalfedges_end());
        const CellIndices li(data_.shalfloops_begin(), data_.shalfloops_end());
        const CellIndices fi(data_.sfaces_begin(), data_.sfaces_end());
        nb::list vertices, edges, loops, faces;
        for (VH v = data_.svertices_begin(); v != data_.svertices_end(); ++v) {
            nb::dict row;
            row["direction"] = encode(xyz(v->point()));
            row["selected"] = v->mark();
            if (data_.is_isolated(v)) {
                row["halfedge"] = nb::none();
                row["face"] = fi[v->incident_sface()];
            } else {
                row["halfedge"] = ei[data_.first_out_edge(v)];
                row["face"] = nb::none();
            }
            vertices.append(row);
        }
        for (EH h = data_.shalfedges_begin(); h != data_.shalfedges_end(); ++h) {
            nb::dict row;
            row["selected"] = h->mark();
            row["normal"] = encode(h->circle());
            row["source"] = vi[h->source()];
            row["target"] = vi[h->target()];
            row["twin"] = ei[h->twin()];
            row["next"] = ei[h->snext()];
            row["previous"] = ei[h->sprev()];
            row["face"] = fi[h->incident_sface()];
            edges.append(row);
        }
        for (auto it = data_.shalfloops_begin(); it != data_.shalfloops_end(); ++it) {
            const LH l(it);
            nb::dict row;
            row["selected"] = l->mark();
            row["normal"] = encode(l->circle());
            row["twin"] = li[l->twin()];
            row["face"] = fi[l->incident_sface()];
            loops.append(row);
        }
        for (FH f = data_.sfaces_begin(); f != data_.sfaces_end(); ++f) {
            nb::dict row;
            row["selected"] = f->mark();
            nb::list cycles;
            for (auto it = f->sface_cycles_begin(); it != f->sface_cycles_end(); ++it) {
                if (it.is_svertex()) cycles.append(nb::make_tuple("vertex", vi[VH(it)]));
                else if (it.is_shalfedge()) cycles.append(nb::make_tuple("halfedge", ei[EH(it)]));
                else if (it.is_shalfloop()) cycles.append(nb::make_tuple("halfloop", li[LH(it)]));
                else throw std::runtime_error("Unrecognized native spherical face cycle");
            }
            row["cycles"] = cycles;
            faces.append(row);
        }
        nb::dict out;
        out["vertices"] = vertices;
        out["halfedges"] = edges;
        out["halfloops"] = loops;
        out["faces"] = faces;
        return out;
    }
};
}

NB_MODULE(_spherical_nef, m)
{
    nb::class_<SphericalNef>(m, "SphericalNef")
        .def_static("content", &SphericalNef::content)
        .def_static("hemisphere", &SphericalNef::hemisphere)
        .def_static("isolated", &SphericalNef::isolated)
        .def_static("arrangement", &SphericalNef::arrangement)
        .def("operation", &SphericalNef::operation)
        .def("transform", &SphericalNef::transform)
        .def("relation", &SphericalNef::relation)
        .def("is_empty", &SphericalNef::is_empty)
        .def("is_sphere", &SphericalNef::is_sphere)
        .def("contains", &SphericalNef::contains)
        .def("locate", &SphericalNef::locate)
        .def("sphere_map", &SphericalNef::sphere_map);
}
