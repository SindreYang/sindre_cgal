// 通用三维 PLC 的原生约束剖分及具有持久句柄的查询快照。
#pragma once
#include "constrained_plc_input.h"
#include <CGAL/make_conforming_constrained_Delaunay_triangulation_3.h>
#include <boost/property_map/function_property_map.hpp>
#include <memory>

namespace constrained_plc {
using namespace tri3;

template<class Kernel>
class PLC
{
    using Pt = typename Kernel::Point_3;
    using CCD = CGAL::Conforming_constrained_Delaunay_triangulation_3<Kernel>;
    using Tr = typename CCD::Triangulation;
    using Cell = typename Tr::Cell_handle;
    using Vertex = typename Tr::Vertex_handle;
    using Facet = typename Tr::Facet;

    std::unique_ptr<CCD> ccd_;
    std::vector<Cell> cells_;
    std::map<Vertex, int> ids_;
    std::vector<int> labels_;
    Rows coordinates_;
    Indices source_rows_;

    std::tuple<bool, int, int> constraint(Facet f) const
    {
        if (!ccd_->is_facet_constrained(f)) f = ccd_->triangulation().mirror_facet(f);
        if (!ccd_->is_facet_constrained(f)) return {false, -1, -1};
        const auto n = ccd_->face_constraint_index(f);
        if (n < 0 || static_cast<std::size_t>(n) >= labels_.size())
            throw std::runtime_error("CGAL returned an unknown PLC patch ID");
        return {true, static_cast<int>(n), labels_[n]};
    }

public:
    PLC(const Rows& rows, const Indices& indices, const Indices& starts, const Indices& patches)
    {
        const auto input = validate(rows, indices, starts, patches);
        labels_ = input.labels;
        std::vector<Pt> points;
        points.reserve(rows.rows());
        std::map<Pt, int, typename Kernel::Less_xyz_3> source;
        for (Eigen::Index i = 0; i < rows.rows(); ++i) {
            const Pt p(rows(i, 0), rows(i, 1), rows(i, 2));
            points.push_back(p);
            source.emplace(p, static_cast<int>(i));
        }
        if (patches.size()) {
            auto patch_map = boost::make_function_property_map<std::size_t>([&](std::size_t f) {
                return input.patch_numbers.at(f);
            });
            ccd_ = std::make_unique<CCD>(CGAL::make_conforming_constrained_Delaunay_triangulation_3(
                points, input.faces, CGAL::parameters::plc_face_id(patch_map).geom_traits(Kernel{})));
        } else {
            ccd_ = std::make_unique<CCD>(CGAL::make_conforming_constrained_Delaunay_triangulation_3(
                points, input.faces, CGAL::parameters::geom_traits(Kernel{})));
        }

        const auto& tr = ccd_->triangulation();
        const auto limit = static_cast<std::size_t>((std::numeric_limits<int>::max)());
        const auto nv = tr.number_of_vertices(), nt = tr.number_of_finite_cells(), nf = ccd_->number_of_constrained_facets();
        if (tr.dimension() != 3 || nt == 0 || nf == 0) throw std::runtime_error("CGAL returned an empty PLC");
        if ((std::max)({nv, nt, nf}) >= limit) throw std::overflow_error("PLC output exceeds int32 capacity");
        coordinates_.resize(nv, 3);
        source_rows_ = Indices::Constant(nv, -1);
        std::set<K::Point_3, K::Less_xyz_3> rounded_vertices;
        std::size_t matched = 0;
        Eigen::Index index = 0;
        for (const auto& v : tr.finite_vertex_handles()) {
            const Pt& p = v->point();
            const Row xyz = rounded(p.x(), p.y(), p.z());
            if (!rounded_vertices.emplace(xyz(0), xyz(1), xyz(2)).second)
                throw std::overflow_error("Distinct PLC vertices collapse at float64 precision");
            coordinates_.row(index) = xyz;
            ids_.emplace(v, static_cast<int>(index));
            const auto s = source.find(p);
            if (s != source.end()) {
                source_rows_(index) = s->second;
                ++matched;
            }
            ++index;
        }
        if (matched != points.size()) throw std::runtime_error("CGAL lost one or more input PLC sites");
        cells_.reserve(nt);
        for (const auto& c : tr.finite_cell_handles()) {
            std::array<K::Point_3, 4> p;
            for (int i = 0; i < 4; ++i) {
                const Row q = coordinates_.row(ids_.at(c->vertex(i)));
                p[i] = K::Point_3(q(0), q(1), q(2));
            }
            if (CGAL::orientation(p[0], p[1], p[2], p[3]) != CGAL::POSITIVE)
                throw std::overflow_error("PLC tetrahedron is degenerate or inverted at float64 precision");
            cells_.push_back(c);
        }
        std::vector<bool> recovered(labels_.size());
        for (const auto& f : ccd_->constrained_facets()) {
            const auto [present, id, label] = constraint(f);
            if (!present) throw std::runtime_error("CGAL returned an unconstrained facet from the constrained range");
            recovered[id] = true;
        }
        if (std::find(recovered.begin(), recovered.end(), false) != recovered.end())
            throw std::runtime_error("CGAL did not recover every requested PLC patch");
    }

    std::tuple<Rows, Indices> get_vertices() const { return {coordinates_, source_rows_}; }

    Matrix get_cells() const
    {
        Matrix out(cells_.size(), 4);
        for (std::size_t i = 0; i < cells_.size(); ++i)
            for (int j = 0; j < 4; ++j) out(i, j) = ids_.at(cells_[i]->vertex(j));
        return out;
    }

    std::size_t get_constrained_facet_count() const { return ccd_->number_of_constrained_facets(); }
    bool is_valid() const { return ccd_->is_valid(); }
    bool is_conforming() const { return ccd_->is_conforming(); }

    std::tuple<Matrix, Indices, Indices> get_constrained_facets() const
    {
        const auto count = ccd_->number_of_constrained_facets();
        Matrix facets(count, 3);
        Indices ids(count), labels(count);
        Eigen::Index i = 0;
        for (const auto& f : ccd_->constrained_facets()) {
            const auto [found, id, label] = constraint(f);
            if (!found || i >= facets.rows()) throw std::runtime_error("Inconsistent native constrained facet range");
            for (int j = 0, k = 0; j < 4; ++j) {
                if (j != f.second) facets(i, k++) = ids_.at(f.first->vertex(j));
            }
            ids(i) = id;
            labels(i++) = label;
        }
        if (i != facets.rows()) throw std::runtime_error("Inconsistent native constrained facet count");
        return {std::move(facets), std::move(ids), std::move(labels)};
    }

    std::tuple<bool, int, int> get_facet_constraint(int cell, int opposite) const
    {
        if (cell < 0 || static_cast<std::size_t>(cell) >= cells_.size() || opposite < 0 || opposite >= 4)
            throw std::invalid_argument("Invalid PLC cell row or opposite vertex slot");
        return constraint(Facet(cells_[cell], opposite));
    }
};

template<class Native>
void register_plc(nb::module_& mod, const char* name)
{
    nb::class_<Native>(mod, name)
        .def(nb::init<const Rows&, const Indices&, const Indices&, const Indices&>(),
             "points"_a, "indices"_a, "starts"_a, "patches"_a)
        .def("get_vertices", &Native::get_vertices)
        .def("get_cells", &Native::get_cells)
        .def("get_constrained_facets", &Native::get_constrained_facets)
        .def("get_constrained_facet_count", &Native::get_constrained_facet_count)
        .def("get_facet_constraint", &Native::get_facet_constraint, "cell"_a, "opposite"_a)
        .def("is_valid", &Native::is_valid)
        .def("is_conforming", &Native::is_conforming);
}
} // namespace constrained_plc
