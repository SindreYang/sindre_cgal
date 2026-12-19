#include "geodesics_exact.h"

#include <CGAL/AABB_face_graph_triangle_primitive.h>
#include <CGAL/AABB_traits_3.h>
#include <CGAL/AABB_tree.h>
#include <CGAL/Surface_mesh_shortest_path.h>

#include <algorithm>
#include <array>
#include <cstdint>
#include <cmath>
#include <iterator>
#include <limits>
#include <optional>
#include <set>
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

using Distance_batch=std::tuple<Eigen::VectorXd,Eigen::VectorXi>;
using Location_batch=std::tuple<Eigen::VectorXi,compas::RowMatrixXi,compas::RowMatrixXd>;
using Simplex_batch=std::tuple<nb::list,Eigen::VectorXd,Eigen::VectorXi>;
using halfedge_descriptor=compas::Mesh::Halfedge_index;

// 直接接收 CGAL 的 visitor 类型，绝不对 XYZ 结果反推经过的单纯形。
struct Simplex_visitor {
    const compas::Mesh& mesh;
    nb::list path;
    void operator()(vertex_descriptor v) {
        path.append(nb::make_tuple("vertex",v.idx()));
    }
    void operator()(halfedge_descriptor h,double t) {
        if (!std::isfinite(t) || t<-BARYCENTRIC_SNAP || t>1.+BARYCENTRIC_SNAP)
            throw std::runtime_error("CGAL returned invalid shortest-path halfedge parameter");
        path.append(nb::make_tuple("halfedge",h.idx(),mesh.source(h).idx(),mesh.target(h).idx(),
                                  std::clamp(t,0.,1.)));
    }
    void operator()(FaceIndex f,const FaceWeights& weights) {
        const auto v=triangle_vertices(f,mesh);
        for (double w:weights)
            if (!std::isfinite(w)) throw std::runtime_error("CGAL returned invalid shortest-path barycentrics");
        path.append(nb::make_tuple("face",f.idx(),nb::make_tuple(v[0].idx(),v[1].idx(),v[2].idx()),
                                  nb::make_tuple(weights[0],weights[1],weights[2])));
    }
};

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
        auto target_locations=checked_face_locations(targets);
        replace_face_sources(sources);
        return collect_paths(target_locations.size(), [&](std::size_t i, auto output) {
            const auto& [face, weights] = target_locations[i];
            return shortest_path_.shortest_path_points_to_source_points(face, weights, output);
        });
    }

    Distance_batch distances_to_vertices(const std::vector<int>& targets) {
        validate_geometric_queries();
        for (int target:targets) checked_vertex(target);
        return collect_distances(targets.size(),[&](std::size_t i) {
            return shortest_path_.shortest_distance_to_source_points(vertex_descriptor(targets[i]));
        });
    }

    Distance_batch distances_from_vertices(const std::vector<int>& sources,const std::vector<int>& targets) {
        validate_geometric_queries();
        for (int target:targets) checked_vertex(target);
        set_vertex_sources(sources); // 距离源序号仍为传入的源列表位置。
        return distances_to_vertices(targets);
    }

    Distance_batch distances_to_faces(const FaceLocations& targets) {
        auto locations=checked_face_locations(targets);
        return collect_distances(locations.size(),[&](std::size_t i) {
            const auto& [f,w]=locations[i];
            return shortest_path_.shortest_distance_to_source_points(f,w);
        });
    }

    Distance_batch distances_from_faces(const FaceLocations& sources,const FaceLocations& targets) {
        auto locations=checked_face_locations(targets);
        replace_face_sources(sources);
        return collect_distances(locations.size(),[&](std::size_t i) {
            const auto& [f,w]=locations[i];
            return shortest_path_.shortest_distance_to_source_points(f,w);
        });
    }

    Simplex_batch simplices_from_faces(const FaceLocations& sources,const FaceLocations& targets) {
        auto locations=checked_face_locations(targets);
        replace_face_sources(sources);
        return collect_simplices(locations.size(),[&](std::size_t i,Simplex_visitor& visit) {
            const auto& [f,w]=locations[i];
            return shortest_path_.shortest_path_sequence_to_source_points(f,w,visit);
        });
    }

    Simplex_batch simplices_to_vertices(const std::vector<int>& targets) {
        validate_geometric_queries();
        for (int target:targets) checked_vertex(target);
        return collect_simplices(targets.size(),[&](std::size_t i,Simplex_visitor& visit) {
            return shortest_path_.shortest_path_sequence_to_source_points(vertex_descriptor(targets[i]),visit);
        });
    }

    Location_batch locate_points(const compas::RowMatrixXd& points) {
        checked_coordinates(points);
        ensure_aabb();
        return collect_locations(points.rows(),[&](Eigen::Index i) {
            return shortest_path_.locate(compas::Point(points(i,0),points(i,1),points(i,2)),*aabb_);
        });
    }

    Location_batch locate_rays(const compas::RowMatrixXd& origins,const compas::RowMatrixXd& directions) {
        checked_coordinates(origins);
        checked_coordinates(directions);
        if (origins.rows()!=directions.rows())
            throw std::invalid_argument("Expected the same number of ray origins and directions");
        std::vector<compas::Kernel::Ray_3> rays;
        rays.reserve(origins.rows());
        for (Eigen::Index i=0;i<origins.rows();++i) {
            const auto end=(origins.row(i)+directions.row(i)).eval();
            if (!end.allFinite() || (end.array()==origins.row(i).array()).all())
                throw std::invalid_argument("Ray direction is zero or is not representable at the origin");
            rays.emplace_back(compas::Point(origins(i,0),origins(i,1),origins(i,2)),
                              compas::Point(end[0],end[1],end[2]));
        }
        ensure_aabb();
        return collect_locations(origins.rows(),[&](Eigen::Index i) {
            // 原生 locate 仅从点交中取最近者；不将共面交叠段伪装为命中点。
            return shortest_path_.locate(rays[i],*aabb_);
        });
    }

    Eigen::VectorXi add_vertex_sources(const std::vector<int>& vertices) {
        validate_geometric_queries();
        for (int vertex:vertices) checked_vertex(vertex);
        return add_sources(vertices.size(),[&](std::size_t i) {
            return shortest_path_.add_source_point(vertex_descriptor(vertices[i]));
        });
    }

    Eigen::VectorXi add_face_sources(const FaceLocations& sources) {
        auto locations=checked_face_locations(sources);
        return add_sources(locations.size(),[&](std::size_t i) {
            return shortest_path_.add_source_point(locations[i]);
        });
    }

    void remove_sources(const std::vector<int>& ids) {
        const std::set<int> remove(ids.begin(),ids.end());
        for (int id:remove)
            if (!std::binary_search(edit_ids_.begin(),edit_ids_.end(),id))
                throw std::invalid_argument("Unknown active geodesic source ID");
        if (remove.empty()) return;
        // CGAL 文档不保证查询重建后的迭代器有效，从公开迭代顺序重新取。
        auto source=shortest_path_.source_points_begin();
        for (int id:edit_ids_) {
            const auto current=source++;
            if (remove.contains(id)) shortest_path_.remove_source_point(current);
        }
        std::erase_if(edit_ids_,[&](int id){return remove.contains(id);});
        ordinal_.clear();
    }

    void clear_sources() { reset_sources(); }

    Eigen::VectorXi get_source_ids() const {
        Eigen::VectorXi result(edit_ids_.size());
        for (std::size_t i=0;i<edit_ids_.size();++i) result(i)=edit_ids_[i];
        return result;
    }

private:
    void checked_vertex(int v) const {
        if (v<0 || v>=n_ || mesh_.is_isolated(vertex_descriptor(v)))
            throw std::invalid_argument("Vertex is out of range or is not on a face");
    }

    static void checked_coordinates(const compas::RowMatrixXd& a) {
        if (a.cols()!=3 || a.rows()>(std::numeric_limits<int>::max)() || !a.allFinite())
            throw std::invalid_argument("Expected finite Nx3 coordinates within the 32-bit row range");
    }

    void validate_geometric_queries() {
        if (geometry_checked_) return;
        if (mesh_.number_of_faces()==0) throw std::invalid_argument("Expected a surface with at least one face");
        // 波前可穿过任意面；定位树也不能接受退化三角形。
        for (FaceIndex f:mesh_.faces()) {
            const auto v=triangle_vertices(f,mesh_);
            if (CGAL::collinear(mesh_.point(v[0]),mesh_.point(v[1]),mesh_.point(v[2])))
                throw std::invalid_argument("Face locations require a surface without degenerate triangles");
        }
        geometry_checked_=true;
    }

    void ensure_aabb() {
        validate_geometric_queries();
        if (!aabb_) {
            aabb_.emplace();
            shortest_path_.build_aabb_tree(*aabb_);
        }
    }

    std::vector<ShortestPath::Face_location> checked_face_locations(const FaceLocations& rows) {
        if (rows.size()>static_cast<std::size_t>((std::numeric_limits<int>::max)()))
            throw std::invalid_argument("Too many geodesic face locations");
        validate_geometric_queries();
        std::vector<ShortestPath::Face_location> result;
        result.reserve(rows.size());
        for (const auto& [f,v,w]:rows) result.push_back(face_location(f,v,w));
        return result;
    }

    void replace_face_sources(const FaceLocations& rows) {
        if (rows.empty()) throw std::invalid_argument("Expected one or more source locations within 32-bit index range");
        const auto locations=checked_face_locations(rows);
        reset_sources();
        for (std::size_t i=0;i<locations.size();++i)
            record(shortest_path_.add_source_point(locations[i]),static_cast<int>(i));
    }

    template<class Insert>
    Eigen::VectorXi add_sources(std::size_t count,Insert insert) {
        constexpr std::int64_t limit=(std::numeric_limits<int>::max)();
        if (count>static_cast<std::size_t>(limit-next_source_id_+1))
            throw std::overflow_error("Geodesic source IDs exceed int32 capacity");
        Eigen::VectorXi ids(count);
        if (!count) return ids;
        if (!editing_) {
            reset_sources();
            editing_=true;
        }
        edit_ids_.reserve(edit_ids_.size()+count);
        for (std::size_t i=0;i<count;++i) {
            insert(i);
            const int id=static_cast<int>(next_source_id_++);
            ids(i)=id;
            edit_ids_.push_back(id);
        }
        ordinal_.clear();
        return ids;
    }

    void prepare_queries() {
        if (shortest_path_.number_of_source_points()==0)
            throw std::invalid_argument("Expected one or more active geodesic sources");
        if (editing_ && (ordinal_.empty() || shortest_path_.changed_since_last_build())) {
            shortest_path_.build_sequence_tree();
            ordinal_.clear();
            auto source=shortest_path_.source_points_begin();
            for (int id:edit_ids_) {
                if (source==shortest_path_.source_points_end())
                    throw std::runtime_error("CGAL source order no longer matches the active source IDs");
                record(source++,id);
            }
            if (source!=shortest_path_.source_points_end())
                throw std::runtime_error("Unexpected sources in the CGAL geodesic source list");
        }
    }

    std::pair<double,int> distance_result(const ShortestPath::Shortest_path_result& result) const {
        if (result.second==shortest_path_.source_points_end())
            return {std::numeric_limits<double>::infinity(),-1};
        const auto id=ordinal_.find(static_cast<const void*>(&(*result.second)));
        const double distance=CGAL::to_double(result.first);
        if (id==ordinal_.end() || !std::isfinite(distance) || distance<0.)
            throw std::runtime_error("CGAL did not produce a valid distance or source");
        return {distance,id->second};
    }

    template<class Query>
    Distance_batch collect_distances(std::size_t n,Query query) {
        prepare_queries();
        Eigen::VectorXd distances(n);
        Eigen::VectorXi sources(n);
        for (std::size_t i=0;i<n;++i) {
            const auto [d,id]=distance_result(query(i));
            distances(i)=d;
            sources(i)=id;
        }
        return {std::move(distances),std::move(sources)};
    }

    template<class Query>
    Simplex_batch collect_simplices(std::size_t n,Query query) {
        prepare_queries();
        nb::list paths;
        Eigen::VectorXd distances(n);
        Eigen::VectorXi sources(n);
        for (std::size_t i=0;i<n;++i) {
            Simplex_visitor visit{mesh_,nb::list()};
            const auto [d,id]=distance_result(query(i,visit));
            if ((id<0)!=(visit.path.size()==0))
                throw std::runtime_error("CGAL returned an inconsistent shortest-path simplex sequence");
            paths.append(visit.path);
            distances(i)=d;
            sources(i)=id;
        }
        return {std::move(paths),std::move(distances),std::move(sources)};
    }

    template<class Query>
    Location_batch collect_locations(Eigen::Index n,Query query) const {
        Eigen::VectorXi faces=Eigen::VectorXi::Constant(n,-1);
        compas::RowMatrixXi vertices=compas::RowMatrixXi::Constant(n,3,-1);
        compas::RowMatrixXd weights=compas::RowMatrixXd::Constant(n,3,std::numeric_limits<double>::quiet_NaN());
        for (Eigen::Index i=0;i<n;++i) {
            auto loc=query(i);
            if (loc.first==compas::Mesh::null_face()) continue;
            for (const double w:loc.second)
                if (!std::isfinite(w) || w< -BARYCENTRIC_SNAP || w>1.+BARYCENTRIC_SNAP)
                    throw std::runtime_error("CGAL produced invalid face location weights");
            snap_to_simplex(loc);
            const auto corners=triangle_vertices(loc.first,mesh_);
            faces(i)=static_cast<int>(loc.first.idx());
            for (int j=0;j<3;++j) {
                vertices(i,j)=static_cast<int>(corners[j].idx());
                weights(i,j)=loc.second[j];
            }
        }
        return {std::move(faces),std::move(vertices),std::move(weights)};
    }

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
        edit_ids_.clear();
        editing_=false;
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
    std::vector<int> edit_ids_;
    std::int64_t next_source_id_=0;
    bool editing_=false;
    bool geometry_checked_=false;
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

    auto distances_to_vertices(const std::vector<int>& targets) { return ctx_.distances_to_vertices(targets); }
    auto distances_from_vertices(const std::vector<int>& sources,const std::vector<int>& targets) {
        return ctx_.distances_from_vertices(sources,targets);
    }
    auto distances_to_faces(const nb::list& targets) {
        return ctx_.distances_to_faces(read_face_locations(targets));
    }
    auto distances_from_faces(const nb::list& sources,const nb::list& targets) {
        return ctx_.distances_from_faces(read_face_locations(sources),read_face_locations(targets));
    }
    auto simplices_from_faces(const nb::list& sources,const nb::list& targets) {
        return ctx_.simplices_from_faces(read_face_locations(sources),read_face_locations(targets));
    }
    auto simplices_to_vertices(const std::vector<int>& targets) { return ctx_.simplices_to_vertices(targets); }
    auto locate_points(const compas::RowMatrixXd& points) { return ctx_.locate_points(points); }
    auto locate_rays(const compas::RowMatrixXd& origins,const compas::RowMatrixXd& directions) {
        return ctx_.locate_rays(origins,directions);
    }
    auto add_vertex_sources(const std::vector<int>& sources) { return ctx_.add_vertex_sources(sources); }
    auto add_face_sources(const nb::list& sources) { return ctx_.add_face_sources(read_face_locations(sources)); }
    void remove_sources(const std::vector<int>& sources) { ctx_.remove_sources(sources); }
    void clear_sources() { ctx_.clear_sources(); }
    auto get_source_ids() const { return ctx_.get_source_ids(); }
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
        .def("distances_to_vertices",&ExactGeodesicSolver::distances_to_vertices)
        .def("distances_from_vertices",&ExactGeodesicSolver::distances_from_vertices)
        .def("distances_to_faces",&ExactGeodesicSolver::distances_to_faces)
        .def("distances_from_faces",&ExactGeodesicSolver::distances_from_faces)
        .def("simplices_from_faces",&ExactGeodesicSolver::simplices_from_faces)
        .def("simplices_to_vertices",&ExactGeodesicSolver::simplices_to_vertices)
        .def("locate_points",&ExactGeodesicSolver::locate_points)
        .def("locate_rays",&ExactGeodesicSolver::locate_rays)
        .def("add_vertex_sources",&ExactGeodesicSolver::add_vertex_sources)
        .def("add_face_sources",&ExactGeodesicSolver::add_face_sources)
        .def("remove_sources",&ExactGeodesicSolver::remove_sources)
        .def("clear_sources",&ExactGeodesicSolver::clear_sources)
        .def("get_source_ids",&ExactGeodesicSolver::get_source_ids)
        .def_prop_ro("num_vertices", &ExactGeodesicSolver::num_vertices);
}
