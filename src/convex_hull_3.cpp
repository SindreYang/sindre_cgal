// 原生三维凸包的图、CGAL::Object、索引三角汤和点集支撑查询。
#include "convex_hull_3_common.h"

#include <CGAL/Extreme_points_traits_adapter_3.h>
#include <CGAL/Object.h>
#include <CGAL/boost/graph/helpers.h>
#include <CGAL/convex_hull_3.h>
#include <CGAL/extreme_point_3.h>
#include <CGAL/property_map.h>
#include <boost/property_map/property_map.hpp>
#include <array>
#include <iterator>
#include <numeric>
#include <string>
#include <tuple>

namespace spatial_hull {
namespace {
using Polyhedron = CGAL::Polyhedron_3<K>;
using Ids = Eigen::VectorXi;
using Result = std::tuple<std::string, Ids, Triangles>;

std::string classify(int d, std::size_t n)
{
    if (d < 0) return "empty";
    if (d == 0) return "point";
    if (d == 1) return "segment";
    if (d == 2) return n == 3 ? "triangle" : "polygon";
    return "polyhedron";
}

template<class Graph>
Result pack(const Graph& mesh, const Sites& sites, int d)
{
    using V = typename boost::graph_traits<Graph>::vertex_descriptor;
    Points points;
    std::map<V, int> ids;
    const auto vpm = get(CGAL::vertex_point, mesh);
    for (auto v : vertices(mesh)) {
        ids.emplace(v, static_cast<int>(points.size()));
        points.push_back(get(vpm, v));
    }
    Triangles result(num_faces(mesh), 3);
    Eigen::Index i = 0;
    for (auto f : faces(mesh)) {
        int j = 0;
        for (auto v : CGAL::vertices_around_face(halfedge(f, mesh), mesh)) {
            if (j == 3) throw std::runtime_error("Expected a native triangular hull face");
            result(i, j++) = ids.at(v);
        }
        if (j != 3) throw std::runtime_error("Expected a native triangular hull face");
        ++i;
    }
    return {classify(d, points.size()), sites.source_indices(points), std::move(result)};
}

Result get_hull(const Rows& rows, const std::string& method)
{
    const Sites sites(rows);
    const int d = rank(sites.points);
    const auto first = sites.points.begin(), last = sites.points.end();
    if (method == "mesh") {
        Mesh graph;
        CGAL::convex_hull_3(first, last, graph);
        return pack(graph, sites, d);
    }
    if (method == "typed") {
        CGAL::Object object;
        CGAL::convex_hull_3(first, last, object);
        if (object.empty())
            return {"empty", Ids(0), Triangles(0, 3)};
        if (const auto* p = CGAL::object_cast<Point>(&object))
            return {"point", sites.source_indices({*p}), Triangles(0, 3)};
        if (const auto* s = CGAL::object_cast<K::Segment_3>(&object))
            return {"segment", sites.source_indices({s->source(), s->target()}), Triangles(0, 3)};
        if (const auto* t = CGAL::object_cast<K::Triangle_3>(&object)) {
            Triangles one(1, 3);
            one.row(0) << 0, 1, 2;
            return {"triangle", sites.source_indices({t->vertex(0), t->vertex(1), t->vertex(2)}), std::move(one)};
        }
        if (const auto* p = CGAL::object_cast<Polyhedron>(&object))
            return pack(*p, sites, d);
        throw std::runtime_error("Unexpected type in the CGAL convex hull object");
    }
    if (method == "indexed_soup") {
        Points vertices;
        std::vector<std::array<std::size_t, 3>> faces;
        CGAL::convex_hull_3(first, last, vertices, faces);
        Triangles output(faces.size(), 3);
        for (std::size_t i = 0; i < faces.size(); ++i)
            for (int j = 0; j < 3; ++j) {
                if (faces[i][j] >= vertices.size())
                    throw std::runtime_error("CGAL returned an invalid indexed hull face");
                output(i, j) = static_cast<int>(faces[i][j]);
            }
        return {classify(d, vertices.size()), sites.source_indices(vertices), std::move(output)};
    }
    throw std::invalid_argument("Expected hull method mesh, typed or indexed_soup");
}

Ids get_extreme_indices(const Rows& rows)
{
    const Sites sites(rows);
    const auto map = boost::make_iterator_property_map(sites.points.begin(), boost::typed_identity_property_map<int>());
    const auto traits = CGAL::make_extreme_points_traits_adapter(map, K());
    std::vector<int> input(sites.points.size()), output;
    std::iota(input.begin(), input.end(), 0);
    CGAL::extreme_points_3(input, std::back_inserter(output), traits);
    Ids result(output.size());
    for (std::size_t i = 0; i < output.size(); ++i) result(i) = sites.source.at(sites.points.at(output[i]));
    return result;
}

Ids support(const Rows& rows, const Rows& directions)
{
    const Sites sites(rows);
    const auto d = read_directions(directions);
    if (sites.points.empty() && !d.empty())
        throw std::invalid_argument("A support query needs at least one point");
    Ids result(d.size());
    for (std::size_t i = 0; i < d.size(); ++i)
        result(i) = sites.source.at(CGAL::extreme_point_3(sites.points, d[i]));
    return result;
}
} // namespace

void bind_primary(nb::module_& m)
{
    m.def("get_hull", &get_hull, "points"_a, "method"_a, nb::call_guard<nb::gil_scoped_release>());
    m.def("get_extreme_indices", &get_extreme_indices, "points"_a, nb::call_guard<nb::gil_scoped_release>());
    m.def("get_support_indices", &support, "points"_a, "directions"_a, nb::call_guard<nb::gil_scoped_release>());
}
} // namespace spatial_hull

NB_MODULE(_convex_hull_3, m)
{
    spatial_hull::bind_primary(m);
    spatial_hull::bind_surface(m);
    spatial_hull::bind_queries(m);
}
