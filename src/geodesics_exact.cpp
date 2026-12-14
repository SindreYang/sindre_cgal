#include "geodesics_exact.h"

#include <CGAL/AABB_face_graph_triangle_primitive.h>
#include <CGAL/AABB_traits_3.h>
#include <CGAL/AABB_tree.h>
#include <CGAL/Surface_mesh_shortest_path.h>

#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace {

using Traits = CGAL::Surface_mesh_shortest_path_traits<compas::Kernel, compas::Mesh>;
using ShortestPath = CGAL::Surface_mesh_shortest_path<Traits>;
using AABBPrimitive = CGAL::AABB_face_graph_triangle_primitive<compas::Mesh>;
using AABBTraits = CGAL::AABB_traits_3<compas::Kernel, AABBPrimitive>;
using AABBTree = CGAL::AABB_tree<AABBTraits>;
using vertex_descriptor = boost::graph_traits<compas::Mesh>::vertex_descriptor;

// Barycentric coordinates are DIMENSIONLESS and bounded in [0, 1], so this threshold is
// scale free -- it is not a length tolerance and does not change meaning with model units.
//
// It repairs a real defect in the composition CGAL itself documents. `locate()` performs an
// inexact CONSTRUCTION under Epick, so for a point lying exactly on a mesh vertex it returns
// coordinates carrying round-off -- measured on a plain planar grid: (0, -6.5919e-17, 1) and
// (-1.1102e-16, 6.0986e-17, 1). `Classify_barycentric_coordinates` then tests EXACTLY, so a
// location that is geometrically ON a vertex is classified as face-interior, and
// `expand_root` roots the wavefront at the wrong place. The failure is silent: no exception,
// and the vertex's own distance comes back as one edge length instead of zero. It is
// intermittent across mesh sizes with identical topology, because it turns on the last bit.
//
// 8 ulps of 1.0 clears the measured round-off by ~16x. A source point genuinely that close to
// a vertex is displaced onto it by at most 8 * DBL_EPSILON of the containing face's extent,
// which is far below any geometric meaning; a source anywhere else is untouched.
constexpr double BARYCENTRIC_SNAP = 8.0 * std::numeric_limits<double>::epsilon();

/**
 * @brief Make a located face position classify as the simplex it geometrically lies on.
 *
 * Drives sub-ulp components (negative round-off included) to exactly zero and renormalizes,
 * so that a point on a vertex reads as BARYCENTRIC_COORDINATES_ON_VERTEX and a point on an
 * edge as ON_BOUNDARY. See BARYCENTRIC_SNAP for why this is not a tolerance on a length.
 */
void snap_to_simplex(ShortestPath::Face_location& location)
{
    auto& b = location.second;
    double total = 0.0;
    for (std::size_t i = 0; i < 3; ++i)
    {
        if (b[i] < BARYCENTRIC_SNAP)
        {
            b[i] = 0.0;
        }
        total += b[i];
    }
    if (!(total > 0.0))
    {
        throw std::runtime_error(
            "exact geodesics: a source point located to degenerate barycentric coordinates");
    }
    for (std::size_t i = 0; i < 3; ++i)
    {
        b[i] /= total;
    }
}

/**
 * @brief Exact-geodesic engine over one surface, reusable across source sets.
 *
 * Holds state on three different clocks. The mesh and its index property maps last as
 * long as the engine. The AABB tree is built on the first point-source query and never
 * again, so a vertex-source-only engine never pays for it. The sequence tree belongs to
 * one source set and is rebuilt by CGAL whenever the sources change -- that is the whole
 * cost of the algorithm and it is not reusable, unlike the heat method's factorization.
 */
// 原生入口也校验面索引，避免路径引擎收到静默丢面的网格。
compas::Mesh checked_path_mesh(Eigen::Ref<compas::RowMatrixXd> v, Eigen::Ref<compas::RowMatrixXi> f)
{
    if (v.cols() != 3 || f.cols() != 3 || !v.allFinite()
        || v.rows() > (std::numeric_limits<int>::max)() || f.rows() > (std::numeric_limits<int>::max)()) {
        throw std::invalid_argument("Expected finite Nx3 vertices and Mx3 triangle indices");
    }
    if (f.size() && (f.minCoeff() < 0 || f.maxCoeff() >= v.rows())) {
        throw std::invalid_argument("Face index out of range");
    }
    auto mesh = compas::mesh_from_vertices_and_faces(v, f);
    if (mesh.number_of_faces() != static_cast<std::size_t>(f.rows())) {
        throw std::invalid_argument("Invalid mesh topology: not all faces could be added");
    }
    return mesh;
}

// 权重按原始三角面行的顶点顺序给出。
using FaceWeights = std::array<double, 3>;
using FaceLocations = std::vector<std::tuple<int, std::array<int, 3>, FaceWeights>>;
using FaceIndex = compas::Mesh::Face_index;

// CGAL 用原生半边定义重心坐标顺序，而非调用方的面行顺序。
std::array<vertex_descriptor, 3> triangle_vertices(FaceIndex face, const compas::Mesh& mesh)
{
    const auto h = mesh.halfedge(face);
    return {mesh.source(h), mesh.target(h), mesh.target(mesh.next(h))};
}

// 只转换这个新入口的列表。不能引入 stl/vector.h：其他编译单元使用
// _types_std 中注册的 VectorInt 和 VectorRowMatrixXd，混用会违反 ODR。
FaceLocations read_face_locations(const nb::list& values)
{
    FaceLocations locations;
    locations.reserve(values.size());
    for (nb::handle item : values) {
        const auto row = nb::cast<nb::tuple>(item);
        if (row.size() != 3) {
            throw std::invalid_argument("Expected face index, vertices, and barycentric weights");
        }
        const auto corners = nb::cast<nb::list>(row[1]);
        const auto weights = nb::cast<nb::list>(row[2]);
        if (corners.size() != 3 || weights.size() != 3) {
            throw std::invalid_argument("Expected three face vertices and three barycentric weights");
        }
        locations.emplace_back(nb::cast<int>(row[0]),
                               std::array<int, 3>{nb::cast<int>(corners[0]), nb::cast<int>(corners[1]), nb::cast<int>(corners[2])},
                               FaceWeights{nb::cast<double>(weights[0]), nb::cast<double>(weights[1]), nb::cast<double>(weights[2])});
    }
    return locations;
}

class ExactContext
{
public:
    ExactContext(
        Eigen::Ref<compas::RowMatrixXd> vertices,
        Eigen::Ref<compas::RowMatrixXi> faces)
        : mesh_(checked_path_mesh(vertices, faces)),
          n_(static_cast<int>(mesh_.number_of_vertices())),
          shortest_path_(mesh_)
    {
        if (n_ < 3)
        {
            throw std::invalid_argument(
                "exact geodesics: a surface needs at least 3 vertices");
        }
    }

    // Surface_mesh_shortest_path holds a reference to mesh_, so the engine must not move.
    ExactContext(const ExactContext&) = delete;
    ExactContext& operator=(const ExactContext&) = delete;

    int num_vertices() const { return n_; }

    using PathBatch = std::tuple<std::vector<compas::RowMatrixXd>, compas::RowMatrixXd, compas::RowMatrixXi>;

    std::tuple<compas::RowMatrixXd, compas::RowMatrixXi> solve(const std::vector<int>& sources)
    {
        set_vertex_sources(sources);
        return harvest();
    }

    std::tuple<compas::RowMatrixXd, compas::RowMatrixXi>
    solve_from_points(Eigen::Ref<compas::RowMatrixXd> points)
    {
        set_point_sources(points);
        return harvest();
    }

    PathBatch paths(const std::vector<int>& sources, const std::vector<int>& targets)
    {
        set_vertex_sources(sources);
        return collect_paths(targets.size(), [&](std::size_t i, auto output) {
            const int target = targets[i];
            if (target < 0 || target >= n_ || mesh_.is_isolated(vertex_descriptor(target))) {
                throw std::invalid_argument("Target vertex is out of range or is not on a face");
            }
            return shortest_path_.shortest_path_points_to_source_points(vertex_descriptor(target), output);
        });
    }

    PathBatch paths_from_points(Eigen::Ref<compas::RowMatrixXd> sources,
                                Eigen::Ref<compas::RowMatrixXd> targets)
    {
        if (targets.cols() != 3 || !targets.allFinite()) {
            throw std::invalid_argument("Expected finite Nx3 target points");
        }
        set_point_sources(sources);
        return collect_paths(static_cast<std::size_t>(targets.rows()), [&](std::size_t i, auto output) {
            auto loc = shortest_path_.locate(
                compas::Point(targets(i, 0), targets(i, 1), targets(i, 2)), *aabb_);
            snap_to_simplex(loc);
            return shortest_path_.shortest_path_points_to_source_points(loc.first, loc.second, output);
        });
    }

    PathBatch paths_from_face_locations(const FaceLocations& sources, const FaceLocations& targets)
    {
        if (sources.empty() || sources.size() > static_cast<std::size_t>((std::numeric_limits<int>::max)())) {
            throw std::invalid_argument("Expected one or more source locations within 32-bit index range");
        }

        // 波前可穿过任意面，不能只验证源与目标的三角面。
        for (FaceIndex face : mesh_.faces()) {
            const auto corners = triangle_vertices(face, mesh_);
            if (CGAL::collinear(mesh_.point(corners[0]), mesh_.point(corners[1]), mesh_.point(corners[2]))) {
                throw std::invalid_argument("Face locations require a surface without degenerate triangles");
            }
        }

        std::vector<ShortestPath::Face_location> source_locations, target_locations;
        source_locations.reserve(sources.size());
        target_locations.reserve(targets.size());
        for (const auto& [id, corners, weights] : sources) source_locations.push_back(face_location(id, corners, weights));
        for (const auto& [id, corners, weights] : targets) target_locations.push_back(face_location(id, corners, weights));

        reset_sources();
        for (std::size_t i = 0; i < source_locations.size(); ++i) {
            record(shortest_path_.add_source_point(source_locations[i]), static_cast<int>(i));
        }
        return collect_paths(target_locations.size(), [&](std::size_t i, auto output) {
            const auto& [face, weights] = target_locations[i];
            return shortest_path_.shortest_path_points_to_source_points(face, weights, output);
        });
    }

private:
    ShortestPath::Face_location face_location(int id, const std::array<int, 3>& input_corners, const FaceWeights& weights) const
    {
        if (id < 0 || static_cast<std::size_t>(id) >= mesh_.number_of_faces()) {
            throw std::invalid_argument("Face location index out of range");
        }
        double sum = 0.0;
        for (const double weight : weights) {
            if (!std::isfinite(weight) || weight < 0.0) {
                throw std::invalid_argument("Face location weights must be finite and non-negative");
            }
            sum += weight;
        }
        // 只纠正权重和的舍入误差，不把有效正权重吸附为零。
        if (std::abs(sum - 1.0) > 1e-8) {
            throw std::invalid_argument("Face location weights must sum to one");
        }
        const FaceIndex face(id);
        const auto corners = triangle_vertices(face, mesh_);
        FaceWeights mapped{};
        for (std::size_t c = 0; c < 3; ++c) {
            std::size_t input_corner = 0;
            while (input_corner < 3 && static_cast<int>(corners[c].idx()) != input_corners[input_corner]) {
                ++input_corner;
            }
            if (input_corner == 3) {
                throw std::invalid_argument("Face location vertices do not match the original face row");
            }
            mapped[c] = weights[input_corner] / sum;
        }
        return {face, mapped};
    }

    void set_vertex_sources(const std::vector<int>& sources)
    {
        if (sources.size() > static_cast<std::size_t>((std::numeric_limits<int>::max)())) {
            throw std::invalid_argument("Too many source vertices");
        }
        reset_sources();
        // Out-of-range indices are ignored and duplicates collapse, matching the heat
        // backend. The recorded ordinal indexes the sequence AS GIVEN, so that
        // `sources[ordinal]` recovers the vertex index.
        std::vector<char> seen(static_cast<std::size_t>(n_), 0);
        int accepted = 0;
        for (std::size_t k = 0; k < sources.size(); ++k)
        {
            const int s = sources[k];
            if (s < 0 || s >= n_ || seen[static_cast<std::size_t>(s)] || mesh_.is_isolated(vertex_descriptor(s)))
            {
                continue;
            }
            seen[static_cast<std::size_t>(s)] = 1;
            record(
                shortest_path_.add_source_point(
                    vertex_descriptor(static_cast<std::size_t>(s))),
                static_cast<int>(k));
            ++accepted;
        }
        if (accepted == 0)
        {
            throw std::invalid_argument(
                "exact geodesics: at least one valid source vertex index is required");
        }
    }

    void set_point_sources(Eigen::Ref<compas::RowMatrixXd> points)
    {
        if (mesh_.number_of_faces() == 0) {
            throw std::invalid_argument("A surface with at least one face is required for point projection");
        }
        if (points.cols() != 3)
        {
            throw std::invalid_argument(
                "exact geodesics: source points require shape (S, 3)");
        }
        if (points.rows() == 0 || points.rows() > (std::numeric_limits<int>::max)())
        {
            throw std::invalid_argument(
                "exact geodesics: requires one or more source points within 32-bit index range");
        }
        if (!points.allFinite())
        {
            throw std::invalid_argument(
                "exact geodesics: source points contain non-finite coordinates");
        }
        if (!aabb_)
        {
            aabb_.emplace();
            shortest_path_.build_aabb_tree(*aabb_);
        }
        reset_sources();
        for (Eigen::Index k = 0; k < points.rows(); ++k)
        {
            const compas::Kernel::Point_3 p(points(k, 0), points(k, 1), points(k, 2));
            // locate() projects to the closest point on the surface. Callers that must
            // bound that projection compose with sindre_cgal.projection, which owns
            // point-to-mesh proximity; imposing a tolerance here would not be unit-free.
            ShortestPath::Face_location location = shortest_path_.locate(p, *aabb_);
            snap_to_simplex(location);
            record(shortest_path_.add_source_point(location), static_cast<int>(k));
        }
    }

    // 只查询给定目标，不生成完整距离场；不可达目标返回空路径。
    template<class Query>
    PathBatch collect_paths(std::size_t size, Query query)
    {
        std::vector<compas::RowMatrixXd> paths;
        paths.reserve(size);
        compas::RowMatrixXd distances(size, 1);
        compas::RowMatrixXi source_ids(size, 1);
        for (std::size_t i = 0; i < size; ++i) {
            std::vector<compas::Point> path;
            const auto result = query(i, std::back_inserter(path));
            if (result.second == shortest_path_.source_points_end()) {
                distances(i, 0) = std::numeric_limits<double>::infinity();
                source_ids(i, 0) = -1;
                paths.emplace_back(0, 3);
                continue;
            }
            const auto it = ordinal_.find(static_cast<const void*>(&(*result.second)));
            const double distance = CGAL::to_double(result.first);
            if (it == ordinal_.end() || !std::isfinite(distance) || distance < 0 || path.empty()) {
                throw std::runtime_error("CGAL did not produce a valid path or source");
            }
            compas::RowMatrixXd out(path.size(), 3);
            for (std::size_t j = 0; j < path.size(); ++j) {
                const auto& p = path[j];
                out.row(j) << p.x(), p.y(), p.z();
            }
            if (!out.allFinite()) throw std::overflow_error("Non-finite geodesic path");
            paths.push_back(std::move(out));
            distances(i, 0) = distance;
            source_ids(i, 0) = it->second;
        }
        return {std::move(paths), std::move(distances), std::move(source_ids)};
    }

    void reset_sources()
    {
        shortest_path_.remove_all_source_points();
        ordinal_.clear();
    }

    /**
     * @brief Remember which ordinal a source iterator stands for.
     *
     * The source points live in a std::list, so std::distance to recover an ordinal
     * would be O(sources) per vertex, O(vertices * sources) overall. List nodes are
     * address stable, so the element address keys an O(1) lookup instead.
     */
    void record(ShortestPath::Source_point_iterator it, int ordinal)
    {
        ordinal_.emplace(static_cast<const void*>(&(*it)), ordinal);
    }

    std::tuple<compas::RowMatrixXd, compas::RowMatrixXi> harvest()
    {
        compas::RowMatrixXd distances(n_, 1);
        compas::RowMatrixXi nearest(n_, 1);
        int unreachable = 0;

        for (vertex_descriptor vd : mesh_.vertices())
        {
            const Eigen::Index row = static_cast<Eigen::Index>(vd.idx());
            const auto result = shortest_path_.shortest_distance_to_source_points(vd);
            // An unreachable vertex yields (-1, source_points_end()), not infinity.
            if (result.second == shortest_path_.source_points_end())
            {
                ++unreachable;
                distances(row, 0) = -1.0;
                nearest(row, 0) = -1;
                continue;
            }
            const auto found = ordinal_.find(static_cast<const void*>(&(*result.second)));
            if (found == ordinal_.end())
            {
                throw std::runtime_error(
                    "exact geodesics: the nearest source could not be identified");
            }
            distances(row, 0) = CGAL::to_double(result.first);
            nearest(row, 0) = found->second;
        }

        if (unreachable > 0)
        {
            throw std::runtime_error(
                "exact geodesics: " + std::to_string(unreachable) +
                " vertices are unreachable from the source set (disconnected component)");
        }
        return {distances, nearest};
    }

    compas::Mesh mesh_;
    int n_;
    ShortestPath shortest_path_;
    std::optional<AABBTree> aabb_;
    std::unordered_map<const void*, int> ordinal_;
};

}  // namespace

/**
 * @brief Exact geodesic distances from source vertices, one shot.
 */
static std::tuple<compas::RowMatrixXd, compas::RowMatrixXi>
pmp_exact_geodesic_distances(
    Eigen::Ref<compas::RowMatrixXd> vertices,
    Eigen::Ref<compas::RowMatrixXi> faces,
    const std::vector<int>& sources)
{
    ExactContext ctx(vertices, faces);
    return ctx.solve(sources);
}

/**
 * @brief Exact geodesic distances from source points located on the surface, one shot.
 */
static std::tuple<compas::RowMatrixXd, compas::RowMatrixXi>
pmp_exact_geodesic_distances_from_points(
    Eigen::Ref<compas::RowMatrixXd> vertices,
    Eigen::Ref<compas::RowMatrixXi> faces,
    Eigen::Ref<compas::RowMatrixXd> points)
{
    ExactContext ctx(vertices, faces);
    return ctx.solve_from_points(points);
}

/**
 * @brief Exact-geodesic solver retaining the mesh across source sets.
 */
class ExactGeodesicSolver
{
public:
    ExactGeodesicSolver(
        Eigen::Ref<compas::RowMatrixXd> vertices,
        Eigen::Ref<compas::RowMatrixXi> faces)
        : ctx_(vertices, faces)
    {
    }

    std::tuple<compas::RowMatrixXd, compas::RowMatrixXi>
    solve(const std::vector<int>& sources) { return ctx_.solve(sources); }

    std::tuple<compas::RowMatrixXd, compas::RowMatrixXi>
    solve_from_points(Eigen::Ref<compas::RowMatrixXd> points)
    {
        return ctx_.solve_from_points(points);
    }

    ExactContext::PathBatch paths(const std::vector<int>& sources, const std::vector<int>& targets)
    {
        return ctx_.paths(sources, targets);
    }

    ExactContext::PathBatch paths_from_points(Eigen::Ref<compas::RowMatrixXd> sources,
                                              Eigen::Ref<compas::RowMatrixXd> targets)
    {
        return ctx_.paths_from_points(sources, targets);
    }

    ExactContext::PathBatch paths_from_face_locations(const nb::list& sources, const nb::list& targets)
    {
        return ctx_.paths_from_face_locations(read_face_locations(sources), read_face_locations(targets));
    }

    int num_vertices() const { return ctx_.num_vertices(); }

private:
    ExactContext ctx_;
};

void bind_exact_geodesics(nb::module_& m)
{
    m.def(
        "exact_geodesic_distances",
        &pmp_exact_geodesic_distances,
        "Exact polyhedral geodesic distances from a set of source vertices.",
        "vertices"_a, "faces"_a, "sources"_a);

    m.def(
        "exact_geodesic_distances_from_points",
        &pmp_exact_geodesic_distances_from_points,
        "Exact polyhedral geodesic distances from source points located on the surface.",
        "vertices"_a, "faces"_a, "points"_a);

    nb::class_<ExactGeodesicSolver>(m, "ExactGeodesicSolver",
        "Exact geodesic solver retaining the mesh and its index maps across source sets.")
        .def(nb::init<Eigen::Ref<compas::RowMatrixXd>, Eigen::Ref<compas::RowMatrixXi>>(),
             "vertices"_a, "faces"_a)
        .def("solve", &ExactGeodesicSolver::solve, "sources"_a)
        .def("solve_from_points", &ExactGeodesicSolver::solve_from_points, "points"_a)
        .def("paths", &ExactGeodesicSolver::paths, "sources"_a, "targets"_a)
        .def("paths_from_points", &ExactGeodesicSolver::paths_from_points, "sources"_a, "targets"_a)
        .def("paths_from_face_locations", &ExactGeodesicSolver::paths_from_face_locations, "sources"_a, "targets"_a)
        .def_prop_ro("num_vertices", &ExactGeodesicSolver::num_vertices);
}
