// 原生动态维 CGAL 剖分的输入、稳定站点号、有限/无限单元及定位转换。
#pragma once
#include "compas.h"
#include <CGAL/Epick_d.h>
#include <CGAL/Triangulation.h>
#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>

namespace tri_nd {
using K = CGAL::Epick_d<CGAL::Dynamic_dimension_tag>;
using Point = K::Point_d;
using Rows = compas::RowMatrixXd;
using Row = Eigen::RowVectorXd;
using Matrix = compas::RowMatrixXi;
using Ids = Eigen::VectorXi;
using Key = std::vector<double>;
using Cells = std::tuple<Matrix, Matrix, Ids>;
using Location = std::tuple<std::string, Ids, Ids>;
using Conflicts = std::tuple<Matrix, Matrix>;

inline int dimension(const Rows& rows)
{
    if (rows.cols() < 2 || rows.cols() > 8 || !rows.allFinite() ||
        rows.rows() >= (std::numeric_limits<int>::max)())
        throw std::invalid_argument("Expected finite (N,D) points with dimension 2 to 8");
    return static_cast<int>(rows.cols());
}

inline Key key(const Row& row, int dim)
{
    if (row.size() != dim || !row.allFinite()) throw std::invalid_argument("Expected finite coordinates matching ambient dimension");
    return Key(row.data(), row.data() + dim);
}

inline int new_id(int index)
{
    if (index >= (std::numeric_limits<int>::max)()) throw std::overflow_error("No more int32 site IDs");
    return index;
}

template<class T>
Matrix pack(const T& rows, int width)
{
    Matrix result(rows.size(), width);
    for (std::size_t i = 0; i < rows.size(); ++i)
        for (int j = 0; j < width; ++j) result(i, j) = rows[i][j];
    return result;
}

template<class Tr>
class State
{
protected:
    using NativePoint = typename Tr::Point;
    using Cell = typename Tr::Full_cell_handle;
    using Vertex = typename Tr::Vertex_handle;
    using Face = typename Tr::Face;
    using Facet = typename Tr::Facet;
    using Locate = typename Tr::Locate_type;

    // 定位和冲突查询由 CGAL 使用可恢复的内部遍历标记，此对象不支持并发访问。
    mutable Tr tr_;
    int ambient_;
    int next_id_ = 0;
    std::map<int, Vertex> vertices_;
    std::map<Vertex, int> vertex_ids_;
    std::map<Key, int> sites_;

    explicit State(const Rows& input) : tr_(dimension(input)), ambient_(static_cast<int>(input.cols())) {}

    Vertex by_id(int id) const
    {
        const auto it = vertices_.find(id);
        if (it == vertices_.end()) throw std::invalid_argument("Unknown or hidden triangulation site ID");
        return it->second;
    }

    int id(Vertex v) const { return tr_.is_infinite(v) ? -1 : vertex_ids_.at(v); }

    void record_visible(Vertex v, int index)
    {
        if (v == Vertex{} || !vertices_.emplace(index, v).second || !vertex_ids_.emplace(v, index).second)
            throw std::runtime_error("Unexpected native triangulation vertex state");
    }

    int record_unweighted(const Key& key, Vertex v)
    {
        const int index = new_id(next_id_);
        record_visible(v, index);
        sites_.emplace(key, index);
        ++next_id_;
        return index;
    }

    template<class GetPoint>
    void refresh_visible(GetPoint&& get_point)
    {
        vertices_.clear();
        vertex_ids_.clear();
        for (auto v = tr_.vertices_begin(); v != tr_.vertices_end(); ++v) {
            if (tr_.is_infinite(v)) continue;
            const auto p = get_point(v);
            Key coords;
            coords.reserve(ambient_);
            for (int i = 0; i < ambient_; ++i) coords.push_back(CGAL::to_double(p.cartesian(i)));
            const auto it = sites_.find(coords);
            if (it == sites_.end()) throw std::runtime_error("CGAL returned an unknown site");
            record_visible(v, it->second);
        }
    }

    struct Located {
        Face face;
        Facet facet;
        Cell cell;
        Locate kind;
        explicit Located(int ambient) : face(ambient), kind(Tr::OUTSIDE_AFFINE_HULL) {}
    };

    Located locate(const NativePoint& p) const
    {
        Located q(ambient_);
        q.cell = tr_.locate(p, q.kind, q.face, q.facet);
        return q;
    }

    Ids cell_indices(Cell c) const
    {
        if (c == Cell{} || tr_.current_dimension() < 0) return Ids(0);
        Ids result(tr_.current_dimension() + 1);
        for (int i = 0; i < result.size(); ++i) result(i) = id(c->vertex(i));
        return result;
    }

    Ids simplex_indices(const Located& q) const
    {
        if (q.kind == Tr::OUTSIDE_AFFINE_HULL || q.kind == Tr::OUTSIDE_CONVEX_HULL) return Ids(0);
        if (q.kind == Tr::IN_FULL_CELL) return cell_indices(q.cell);
        if (q.kind == Tr::IN_FACET) {
            Ids result(tr_.current_dimension());
            const Cell c = q.facet.full_cell();
            for (int i = 0, j = 0; i <= tr_.current_dimension(); ++i)
                if (i != q.facet.index_of_covertex()) result(j++) = id(c->vertex(i));
            return result;
        }
        const int n = q.kind == Tr::ON_VERTEX ? 1 : q.face.face_dimension() + 1;
        Ids result(n);
        for (int i = 0; i < n; ++i) result(i) = id(q.face.full_cell()->vertex(q.face.index(i)));
        return result;
    }

    Location get_location_for(const NativePoint& p) const
    {
        const auto q = locate(p);
        constexpr const char* kinds[]{"vertex", "face", "facet", "full_cell", "outside_convex_hull", "outside_affine_hull"};
        return {kinds[q.kind], simplex_indices(q),
                q.kind == Tr::OUTSIDE_AFFINE_HULL ? Ids(0) : cell_indices(q.cell)};
    }

    std::vector<Cell> cell_handles(bool include_infinite) const
    {
        std::vector<Cell> cells;
        if (tr_.current_dimension() < 0) return cells;
        for (auto c = tr_.full_cells_begin(); c != tr_.full_cells_end(); ++c)
            if (include_infinite || !tr_.is_infinite(c)) {
                if (cells.size() >= static_cast<std::size_t>((std::numeric_limits<int>::max)()))
                    throw std::overflow_error("Too many native cells for int32 row indices");
                cells.push_back(c);
            }
        return cells;
    }

    template<bool Weighted>
    Conflicts conflict_zone(const NativePoint& p) const
    {
        const int dimension = tr_.current_dimension();
        if (dimension < (Weighted ? 1 : 2)) throw std::invalid_argument("Dimension too small for a conflict query");
        const auto q = locate(p);
        if (q.kind == Tr::OUTSIDE_AFFINE_HULL) throw std::invalid_argument("Conflict query must lie within the affine hull");
        std::vector<Cell> cells;
        if (tr_.is_in_conflict(p, q.cell))
            tr_.compute_conflict_zone(p, q.cell, std::back_inserter(cells));
        const std::set<Cell> region(cells.begin(), cells.end());
        std::vector<std::vector<int>> boundary;
        for (const auto& c : cells) {
            for (int i = 0; i <= dimension; ++i) {
                if (region.contains(c->neighbor(i))) continue;
                std::vector<int> facet;
                for (int j = 0; j <= dimension; ++j)
                    if (j != i) facet.push_back(id(c->vertex(j)));
                boundary.push_back(std::move(facet));
            }
        }
        Matrix members(cells.size(), dimension + 1);
        for (std::size_t i = 0; i < cells.size(); ++i) members.row(i) = cell_indices(cells[i]).transpose();
        return {std::move(members), pack(boundary, dimension)};
    }

public:
    int get_dimension() const { return tr_.current_dimension(); }
    bool is_valid() const { return tr_.is_valid(); }

    Cells get_cells(bool include_infinite) const
    {
        const auto cells = cell_handles(include_infinite);
        const auto width = tr_.current_dimension() + 1;
        Matrix indices(cells.size(), width), neighbors(cells.size(), width);
        Ids infinite(cells.size());
        std::map<Cell, int> which;
        for (std::size_t i = 0; i < cells.size(); ++i) which.emplace(cells[i], static_cast<int>(i));
        for (std::size_t i = 0; i < cells.size(); ++i) {
            const Cell c = cells[i];
            infinite(i) = tr_.is_infinite(c);
            indices.row(i) = cell_indices(c).transpose();
            for (int j = 0; j < width; ++j) {
                const auto it = which.find(c->neighbor(j));
                neighbors(i, j) = it == which.end() ? -1 : it->second;
            }
        }
        return {std::move(indices), std::move(neighbors), std::move(infinite)};
    }

    Ids get_visible_vertices() const
    {
        Ids result(vertices_.size());
        Eigen::Index i = 0;
        for (const auto& [id, v] : vertices_) result(i++) = id;
        return result;
    }
};

template<class Native, class Python>
void register_common(Python& py)
{
    py.def("get_dimension", [](const Native& s) { return s.get_dimension(); })
        .def("get_cells", [](const Native& s, bool b) { return s.get_cells(b); }, "include_infinite"_a)
        .def("get_visible_vertices", [](const Native& s) { return s.get_visible_vertices(); })
        .def("is_valid", [](const Native& s) { return s.is_valid(); });
}
} // namespace tri_nd
