// CGAL Nef 精确凸分解；余下的输入/输出壳检查在独立编译单元。
#include "convex_decomposition_contract.h"
#include <nanobind/stl/pair.h>
#include <nanobind/stl/vector.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Nef_3/SNC_indexed_items.h>
#include <CGAL/Nef_polyhedron_3.h>
#include <CGAL/Polyhedron_3.h>
#include <CGAL/convex_decomposition_3.h>
#include <array>
#include <cstddef>
#include <limits>
#include <map>
#include <stdexcept>
#include <vector>

namespace convex_decomposition {
namespace {
using K=CGAL::Exact_predicates_exact_constructions_kernel;
using P=K::Point_3;
using FT=K::FT;
using ExactMesh=CGAL::Surface_mesh<P>;
using Nef=CGAL::Nef_polyhedron_3<K,CGAL::SNC_indexed_items>;
using Poly=CGAL::Polyhedron_3<K>;
using Tri=std::array<int,3>;

P exact_point(VRef points,Eigen::Index i)
{
    return P(points(i,0),points(i,1),points(i,2));
}

int index(std::size_t n)
{
    if (n>=static_cast<std::size_t>((std::numeric_limits<int>::max)()))
        throw std::overflow_error("Convex piece exceeds int32 array limits");
    return static_cast<int>(n);
}

Piece convert(const Poly& poly,FT& sum)
{
    if (poly.size_of_vertices()<4 || poly.size_of_facets()<4 || !poly.is_closed() || !poly.is_valid())
        throw std::runtime_error("CGAL did not produce a closed convex shell");
    std::vector<P> vertices;
    std::map<Poly::Vertex_const_handle,int> ids;
    vertices.reserve(poly.size_of_vertices());
    for (auto it=poly.vertices_begin();it!=poly.vertices_end();++it) {
        ids.emplace(it,index(vertices.size()));
        vertices.push_back(it->point());
    }
    std::vector<Tri> triangles;
    for (auto face=poly.facets_begin();face!=poly.facets_end();++face) {
        std::vector<int> polygon;
        auto h=face->facet_begin();
        const auto start=h;
        do {polygon.push_back(ids.at(h->vertex()));} while (++h!=start);
        if (polygon.size()<3)
            throw std::runtime_error("Unexpected degenerate facet in convex shell");
        if (polygon.size()==3) {
            triangles.push_back({polygon[0],polygon[1],polygon[2]});
        } else {
            // 凸多边形以精确重心扇形三角化，保留多边形边上的所有顶点，
            // 不因相邻边共线而丢掉共享边的端点。
            FT x(0),y(0),z(0);
            for(auto i : polygon) {
                x+=vertices[i].x(); y+=vertices[i].y(); z+=vertices[i].z();
            }
            const FT n(index(polygon.size()));
            const int center=index(vertices.size());
            vertices.emplace_back(x/n,y/n,z/n);
            for (std::size_t i=0;i<polygon.size();++i)
                triangles.push_back({polygon[i],polygon[(i+1)%polygon.size()],center});
        }
    }

    // 支撑面验证：所有凸体顶点应位于每个外定向三角形的内侧或其平面上。
    FT volume(0);
    const P& origin=vertices.front();
    for (const auto& t : triangles) {
        const auto& a=vertices[t[0]], &b=vertices[t[1]], &c=vertices[t[2]];
        if (CGAL::collinear(a,b,c))
            throw std::runtime_error("Degenerate exact triangle in convex shell");
        for (const auto& v : vertices)
            if (CGAL::orientation(a,b,c,v)==CGAL::POSITIVE)
                throw std::runtime_error("Decomposed piece does not have outward convex supporting faces");
        volume+=CGAL::volume(origin,a,b,c);
    }
    if (CGAL::sign(volume)!=CGAL::POSITIVE)
        throw std::runtime_error("Decomposed piece does not have positive exact volume");
    sum+=volume;

    V out_v(index(vertices.size()),3);
    F out_f(index(triangles.size()),3);
    for (std::size_t i=0;i<vertices.size();++i) {
        const auto& p=vertices[i];
        out_v.row(i)<<CGAL::to_double(CGAL::exact(p.x())),CGAL::to_double(CGAL::exact(p.y())),
                      CGAL::to_double(CGAL::exact(p.z()));
    }
    for (std::size_t i=0;i<triangles.size();++i)
        out_f.row(i)<<triangles[i][0],triangles[i][1],triangles[i][2];
    if (!out_v.allFinite())
        throw std::overflow_error("Exact piece vertices exceed float64 range");
    return {std::move(out_v),std::move(out_f)};
}
}

std::vector<Piece> run(VRef points,FRef faces)
{
    check_input(points,faces);
    ExactMesh mesh;
    mesh.reserve(index(points.rows()),index(faces.rows()*std::size_t(3)),index(faces.rows()));
    for (Eigen::Index i=0;i<points.rows();++i)
        mesh.add_vertex(exact_point(points,i));
    FT original(0);
    const P origin=exact_point(points,0);
    for (Eigen::Index i=0;i<faces.rows();++i) {
        const auto a=ExactMesh::Vertex_index(faces(i,0)), b=ExactMesh::Vertex_index(faces(i,1)),
                   c=ExactMesh::Vertex_index(faces(i,2));
        if (mesh.add_face(a,b,c)==ExactMesh::null_face())
            throw std::invalid_argument("Exact mesh conversion rejected a face");
        original+=CGAL::volume(origin,mesh.point(a),mesh.point(b),mesh.point(c));
    }
    if (CGAL::sign(original)!=CGAL::POSITIVE)
        throw std::invalid_argument("Shell must enclose positive exact volume");
    Nef solid(mesh);
    if (!solid.is_valid() || !solid.is_simple() || !solid.is_bounded())
        throw std::invalid_argument("Nef conversion requires a simple bounded solid");
    CGAL::convex_decomposition_3(solid);
    if (!solid.is_valid())
        throw std::runtime_error("CGAL decomposition returned an invalid Nef partition");
    std::vector<Piece> result;
    FT total(0);
    auto volume=solid.volumes_begin();
    if (volume==solid.volumes_end() || volume->mark())
        throw std::runtime_error("Decomposed solid has no unmarked exterior");
    for (++volume;volume!=solid.volumes_end();++volume) {
        if (!volume->mark()) continue;
        const auto shell=volume->shells_begin();
        if (shell==volume->shells_end() || std::next(shell)!=volume->shells_end())
            throw std::runtime_error("Expected one shell per convex volume");
        Poly p;
        solid.convert_inner_shell_to_polyhedron(shell,p);
        result.push_back(convert(p,total));
    }
    if (result.empty() || total!=original)
        throw std::runtime_error("Exact convex partition did not conserve the original volume");
    check_output(points,faces,result);
    return result;
}
}

NB_MODULE(_convex_decomposition_3,m)
{
    m.def("decompose", &convex_decomposition::run, nb::call_guard<nb::gil_scoped_release>());
    m.def("approximate", &convex_decomposition::approximate, nb::call_guard<nb::gil_scoped_release>());
}
