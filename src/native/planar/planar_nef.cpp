// 精确 Nef 平面集合：集合运算保留开边界与低维部分。
#include "compas.h"
#include <CGAL/Simple_cartesian.h>
#include <CGAL/Exact_rational.h>
#include <CGAL/Fraction_traits.h>
#include <CGAL/Extended_cartesian.h>
#include <CGAL/Nef_polyhedron_2.h>
#include <CGAL/Polygon_2.h>
#include <nanobind/stl/vector.h>
#include <algorithm>
#include <cmath>
#include <memory>
#include <sstream>
#include <unordered_map>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {
using FT=CGAL::Exact_rational;
using K=CGAL::Simple_cartesian<FT>;
using Nef=CGAL::Nef_polyhedron_2<CGAL::Extended_cartesian<FT>>;
using P=Nef::Point;
using Rows=Eigen::Ref<const compas::RowMatrixXd>;

using Points = std::vector<P>;
using VH = Nef::Explorer::Vertex_const_handle;
using EH = Nef::Explorer::Halfedge_const_handle;
using FH = Nef::Explorer::Face_const_handle;

Points points_from_rows(Rows rows, Eigen::Index minimum)
{
    if (rows.rows() < minimum || rows.cols() != 2 || !rows.allFinite())
        throw std::invalid_argument("Expected finite Nx2 coordinates with sufficient points");
    Points points;
    points.reserve(rows.rows());
    for (Eigen::Index i = 0; i < rows.rows(); ++i)
        points.emplace_back(rows(i, 0), rows(i, 1));
    return points;
}

Points polygon_points(Rows rows)
{
    auto points = points_from_rows(rows, 3);
    if (points.front() == points.back()) points.pop_back();
    if (points.size() < 3)
        throw std::invalid_argument("A polygon needs at least 3 distinct points");
    const CGAL::Polygon_2<K> poly(points.begin(), points.end());
    if (!poly.is_simple() || poly.orientation() == CGAL::COLLINEAR)
        throw std::invalid_argument("Expected a simple nondegenerate polygon");
    if (poly.orientation() == CGAL::CLOCKWISE)
        std::reverse(points.begin(), points.end());
    return points;
}

std::string exact_text(const FT& value)
{
    using Fraction = CGAL::Fraction_traits<FT>;
    Fraction::Numerator_type numerator;
    Fraction::Denominator_type denominator;
    Fraction::Decompose()(value, numerator, denominator);
    std::ostringstream out;
    out << numerator << '/' << denominator;
    return out.str();
}

nb::tuple exact_xy(const FT& x, const FT& y)
{
    return nb::make_tuple(exact_text(x), exact_text(y));
}

// 以底层对象身份编号，不把 CGAL 迭代器暴露给 Python。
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
    template<class Handle> std::size_t operator[](Handle h) const
    {
        return values_.at(std::addressof(*h));
    }
};

template<class It, class Handle>
std::size_t cell_index(It begin, It end, Handle h)
{
    std::size_t index = 0;
    for (; begin != end; ++begin, ++index)
        if (Handle(begin) == h) return index;
    throw std::runtime_error("Native planar cell is not part of this set");
}

class PlanarNef {
    Nef data_;
    explicit PlanarNef(Nef n):data_(std::move(n)) {}

    nb::object describe(const Nef::Object_handle& hit) const
    {
        if (hit.empty()) return nb::none();
        const auto e = data_.explorer();
        VH v;
        EH h;
        FH f;
        if (CGAL::assign(v, hit)) {
            if (!e.is_standard(v)) return nb::none(); // 只报告平面上的有限命中。
            return nb::make_tuple("vertex", cell_index(e.vertices_begin(), e.vertices_end(), v), e.mark(v));
        }
        if (CGAL::assign(h, hit)) {
            if (e.is_frame_edge(h)) return nb::none();
            return nb::make_tuple("halfedge", cell_index(e.halfedges_begin(), e.halfedges_end(), h), e.mark(h));
        }
        if (CGAL::assign(f, hit))
            return nb::make_tuple("face", cell_index(e.faces_begin(), e.faces_end(), f), e.mark(f));
        throw std::runtime_error("Unrecognized native planar cell");
    }

public:
    static PlanarNef content(bool complete)
    {
        return PlanarNef(Nef(complete ? Nef::COMPLETE : Nef::EMPTY));
    }

    static PlanarNef polygon(Rows rows, bool closed)
    {
        const auto points = polygon_points(rows);
        return PlanarNef(Nef(points.begin(), points.end(), closed ? Nef::INCLUDED : Nef::EXCLUDED));
    }

    static PlanarNef degenerate(Rows rows, unsigned count)
    {
        if (count != 1 && count != 2) throw std::invalid_argument("Expected a point or segment");
        const auto points = points_from_rows(rows, count);
        if (points.size() != count || (count == 2 && points.front() == points.back()))
            throw std::invalid_argument("Expected one point or two distinct segment endpoints");
        return PlanarNef(Nef(points.begin(), points.end(), Nef::INCLUDED));
    }

    static PlanarNef collection(const std::vector<compas::RowMatrixXd>& rows, bool polys)
    {
        if (rows.empty()) return content(false);
        std::vector<Points> parts;
        parts.reserve(rows.size());
        for (const auto& r : rows) {
            if (polys) {
                parts.push_back(polygon_points(r));
            } else {
                auto points = points_from_rows(r, 1);
                if (std::adjacent_find(points.begin(), points.end()) != points.end())
                    throw std::invalid_argument("Consecutive polyline points must be distinct");
                parts.push_back(std::move(points));
            }
        }
        using Range = std::pair<Points::const_iterator, Points::const_iterator>;
        std::vector<Range> ranges;
        ranges.reserve(parts.size());
        for (const auto& points : parts) ranges.emplace_back(points.begin(), points.end());
        // 保持上游 POLYGONS/JOIN 与 POLYLINES 为不同路径，非奇偶填充。
        if (polys)
            return PlanarNef(Nef(ranges.begin(), ranges.end(), Nef::POLYGONS, Nef::JOIN));
        return PlanarNef(Nef(ranges.begin(), ranges.end(), Nef::POLYLINES));
    }

    static PlanarNef halfplane(double a,double b,double c,bool closed)
    {
        if (!std::isfinite(a)||!std::isfinite(b)||!std::isfinite(c)||(a==0.&&b==0.))
            throw std::invalid_argument("Expected finite half-plane coefficients with nonzero normal");
        return PlanarNef(Nef(Nef::Line(FT(a),FT(b),FT(c)),closed?Nef::INCLUDED:Nef::EXCLUDED));
    }
    PlanarNef operation(const PlanarNef& right,int op) const
    {
        if(op==0) return PlanarNef(data_.intersection(right.data_));
        if(op==1) return PlanarNef(data_.join(right.data_));
        if(op==2) return PlanarNef(data_.difference(right.data_));
        if(op==3) return PlanarNef(data_.symmetric_difference(right.data_));
        throw std::invalid_argument("Unknown planar set operation");
    }
    PlanarNef transform(int op) const
    {
        if(op==0) return PlanarNef(data_.complement());
        if(op==1) return PlanarNef(data_.interior());
        if(op==2) return PlanarNef(data_.closure());
        if(op==3) return PlanarNef(data_.boundary());
        throw std::invalid_argument("Unknown planar set transformation");
    }
    bool is_empty() const { return data_.is_empty(); }
    bool is_plane() const { return data_.is_plane(); }
    bool relation(const PlanarNef& other, int op) const
    {
        if (op == 0) return data_ == other.data_;
        if (op == 1) return data_ <= other.data_;
        if (op == 2) return data_ < other.data_;
        throw std::invalid_argument("Unknown planar set relation");
    }

    nb::object locate(double x, double y) const
    {
        if (!std::isfinite(x) || !std::isfinite(y))
            throw std::invalid_argument("Expected finite planar query point");
        return describe(data_.locate(P(FT(x), FT(y))));
    }

    nb::object ray(double x, double y, double dx, double dy, bool skeleton) const
    {
        if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(dx) || !std::isfinite(dy)
            || (dx == 0. && dy == 0.))
            throw std::invalid_argument("Expected finite ray and a nonzero direction");
        const P p{FT(x), FT(y)};
        const Nef::Direction d{FT(dx), FT(dy)};
        return describe(skeleton ? data_.ray_shoot_to_boundary(p, d) : data_.ray_shoot(p, d));
    }

    nb::dict topology() const
    {
        const auto e = data_.explorer();
        const CellIndices vi(e.vertices_begin(), e.vertices_end());
        const CellIndices ei(e.halfedges_begin(), e.halfedges_end());
        const CellIndices fi(e.faces_begin(), e.faces_end());
        nb::list vertices, halfedges, faces;
        for (VH v = e.vertices_begin(); v != e.vertices_end(); ++v) {
            nb::dict row;
            row["selected"] = e.mark(v);
            if (e.is_standard(v)) {
                const auto p = e.point(v);
                row["point"] = exact_xy(p.x(), p.y());
                row["frame_ray"] = nb::none();
            } else {
                const auto ray = e.ray(v);
                const auto p = ray.source();
                const auto d = ray.to_vector();
                row["point"] = nb::none();
                row["frame_ray"] = nb::make_tuple(exact_xy(p.x(), p.y()), exact_xy(d.x(), d.y()));
            }
            if (e.is_isolated(v)) {
                row["halfedge"] = nb::none();
                row["face"] = fi[e.face(v)];
            } else {
                row["halfedge"] = ei[e.first_out_edge(v)];
                row["face"] = nb::none();
            }
            vertices.append(row);
        }
        for (EH h = e.halfedges_begin(); h != e.halfedges_end(); ++h) {
            nb::dict row;
            row["selected"] = e.mark(h);
            row["frame"] = e.is_frame_edge(h);
            row["source"] = vi[e.source(h)];
            row["target"] = vi[e.target(h)];
            row["twin"] = ei[e.twin(h)];
            row["next"] = ei[e.next(h)];
            row["previous"] = ei[e.previous(h)];
            row["face"] = fi[e.face(h)];
            halfedges.append(row);
        }
        for (FH f = e.faces_begin(); f != e.faces_end(); ++f) {
            nb::dict row;
            row["selected"] = e.mark(f);
            row["outside_frame"] = f == e.faces_begin();
            const auto h = e.halfedge(f);
            row["outer"] = h == EH() ? nb::object(nb::none()) : nb::cast(ei[h]);
            nb::list holes, isolated;
            for (auto it = e.holes_begin(f); it != e.holes_end(f); ++it)
                holes.append(ei[EH(it)]);
            for (auto it = e.isolated_vertices_begin(f); it != e.isolated_vertices_end(f); ++it)
                isolated.append(vi[VH(it)]);
            row["holes"] = holes;
            row["isolated_vertices"] = isolated;
            faces.append(row);
        }
        nb::dict out;
        out["vertices"] = vertices;
        out["halfedges"] = halfedges;
        out["faces"] = faces;
        return out;
    }

    Eigen::VectorXi contains(Rows rows) const
    {
        if (rows.cols()!=2 || !rows.allFinite())
            throw std::invalid_argument("Expected finite Nx2 query coordinates");
        Eigen::VectorXi out(rows.rows());
        for(Eigen::Index i=0;i<rows.rows();++i) {
            const auto object=data_.locate(P(rows(i,0),rows(i,1)));
            out(i)=data_.contains(object);
        }
        return out;
    }
};
}

NB_MODULE(_planar_nef,m)
{
    nb::class_<PlanarNef>(m,"PlanarNef")
        .def_static("content",&PlanarNef::content)
        .def_static("polygon",&PlanarNef::polygon)
        .def_static("degenerate",&PlanarNef::degenerate)
        .def_static("collection",&PlanarNef::collection)
        .def_static("halfplane",&PlanarNef::halfplane)
        .def("operation",&PlanarNef::operation)
        .def("transform",&PlanarNef::transform)
        .def("is_empty",&PlanarNef::is_empty)
        .def("is_plane",&PlanarNef::is_plane)
        .def("contains",&PlanarNef::contains)
        .def("relation",&PlanarNef::relation)
        .def("locate",&PlanarNef::locate)
        .def("ray",&PlanarNef::ray)
        .def("topology",&PlanarNef::topology);
}
