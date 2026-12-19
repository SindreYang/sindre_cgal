// 使用 CGAL 原生虚拟接缝，不复制三维网格，按原始面角返回 UV。
#include "surface_uv_contract.h"
#include <CGAL/Surface_mesh_parameterization/parameterize.h>
#include <CGAL/boost/graph/Seam_mesh.h>
#include <boost/property_map/property_map.hpp>
#include <array>
#include <cmath>
#include <unordered_map>

namespace surface_uv {
namespace {

MatD parameterize_virtual_seams(VRef v, FRef f, FRef seam_edges)
{
    if (seam_edges.cols() != 2 || seam_edges.rows() == 0)
        throw std::invalid_argument("Expected at least one seam edge with two original endpoints");
    auto base = checked_triangle_surface(v, f);
    for (auto face : base.faces()) {
        const auto h = base.halfedge(face);
        if (!std::isnormal(CGAL::squared_area(base.point(base.source(h)), base.point(base.target(h)),
                                              base.point(base.target(base.next(h))))))
            throw std::invalid_argument("Virtual seam UV requires representable squared triangle areas");
    }

    auto cut_edges = base.add_property_map<Mesh::Edge_index, bool>("e:virtual_uv_seam", false).first;
    auto cut_vertices = base.add_property_map<Vertex, bool>("v:virtual_uv_seam", false).first;
    CGAL::Seam_mesh<Mesh, decltype(cut_edges), decltype(cut_vertices)> seam(base, cut_edges, cut_vertices);
    using View = decltype(seam);
    using SeamHalfedge = View::halfedge_descriptor;
    using SeamVertex = View::vertex_descriptor;
    for (Eigen::Index i = 0; i < seam_edges.rows(); ++i) {
        const int a = seam_edges(i, 0), b = seam_edges(i, 1);
        if (a < 0 || b < 0 || a >= v.rows() || b >= v.rows() || a == b)
            throw std::invalid_argument("Invalid seam endpoint index");
        if (!seam.add_seam(Vertex(a), Vertex(b)))
            throw std::invalid_argument("Each seam edge must be an existing non-boundary edge and unique");
    }

    if (!CGAL::is_valid_polygon_mesh(seam) || !CGAL::is_triangle_mesh(seam))
        throw std::invalid_argument("Virtual seams do not form a valid triangulated view");
    std::vector<SeamHalfedge> boundaries;
    CGAL::extract_boundary_cycles(seam, std::back_inserter(boundaries));
    const auto chi = static_cast<Eigen::Index>(num_vertices(seam))
        - static_cast<Eigen::Index>(num_edges(seam)) + static_cast<Eigen::Index>(num_faces(seam));
    auto shells = base.add_property_map<Mesh::Face_index, std::size_t>("f:virtual_uv_component", 0).first;
    if (boundaries.size() != 1 || chi != 1 || PMP::connected_components(seam, shells) != 1)
        throw std::invalid_argument("Seams must produce one connected disk with a simple boundary cycle");

    std::unordered_map<SeamVertex, Point2> coordinates;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (auto corner : vertices(seam)) coordinates.emplace(corner, Point2(nan, nan));
    const auto border = boundaries[0];
    if (CGAL::halfedges_around_face(border, seam).size() < 3)
        throw std::invalid_argument("Virtual seam boundary needs at least three vertices");
    const auto status = SMP::parameterize(seam, border, boost::make_assoc_property_map(coordinates));
    if (status != SMP::OK)
        throw std::runtime_error(std::string("CGAL virtual seam parameterization failed: ") + SMP::get_error_message(status));
    for (const auto& [vertex, uv] : coordinates) {
        if (!std::isfinite(uv.x()) || !std::isfinite(uv.y()))
            throw std::runtime_error("CGAL did not assign finite UV to every seam sector");
    }
    std::vector<Point2> outline;
    for (auto h : CGAL::halfedges_around_face(border, seam)) outline.push_back(coordinates.at(seam.source(h)));
    if (!CGAL::is_simple_2(outline.begin(), outline.end(), compas::Kernel{}))
        throw std::runtime_error("Virtual seam parameterization produced a self-intersecting boundary");

    MatD result(3 * f.rows(), 2);
    auto sign = CGAL::COLLINEAR;
    for (auto face : base.faces()) {
        const auto i = face.idx();
        auto h = seam.halfedge(face);
        std::array<Point2, 3> p;
        std::array<bool, 3> matched{false, false, false};
        for (int j = 0; j < 3; ++j) {
            const auto sector = seam.target(h);
            const auto src = base.target(static_cast<Halfedge>(sector)).idx();
            int k = 0;
            for (; k < 3; ++k)
                if (src == static_cast<std::size_t>(f(i, k))) break;
            if (k == 3 || matched[k])
                throw std::runtime_error("Virtual seam view did not preserve original face corners");
            matched[k] = true;
            p[k] = coordinates.at(sector);
            result.row(3 * i + k) << p[k].x(), p[k].y();
            h = seam.next(h);
        }
        const auto current = CGAL::orientation(p[0], p[1], p[2]);
        if (current == CGAL::COLLINEAR || (sign != CGAL::COLLINEAR && current != sign))
            throw std::runtime_error("Virtual seam parameterization contains a flipped or degenerate corner triangle");
        sign = current;
    }
    if (sign == CGAL::CLOCKWISE) result.col(1) *= -1.0;
    return result;
}

} // namespace

void bind_uv_seams(nb::module_& m)
{
    m.def("parameterize_virtual_seams", &parameterize_virtual_seams);
}
} // namespace surface_uv
