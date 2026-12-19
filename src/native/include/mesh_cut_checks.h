// 裁剪与共细化共用同一个精确拓扑边界。
#pragma once
#include "compas.h"
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/Polygon_mesh_processing/orientation.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <CGAL/boost/graph/helpers.h>
#include <CGAL/boost/graph/iterator.h>
#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
namespace PMP=CGAL::Polygon_mesh_processing;
namespace params=CGAL::parameters;
using K=CGAL::Exact_predicates_exact_constructions_kernel;
using Point=K::Point_3;
using Mesh=CGAL::Surface_mesh<Point>;
using D=compas::RowMatrixXd;
using I=compas::RowMatrixXi;
using Vertices=Eigen::Ref<const D>;
using Faces=Eigen::Ref<const I>;
using Result=std::tuple<D,Eigen::VectorXi,Eigen::VectorXi>;

class CutMesh {
public:
    static constexpr int limit=(std::numeric_limits<int>::max)();

    static Mesh from_triangles(Vertices vertices,Faces faces,bool allow_self_intersection=false)
    {
        if (vertices.cols()!=3 || faces.cols()!=3 || !vertices.allFinite() ||
            vertices.rows()>limit || faces.rows()>limit)
            throw std::invalid_argument("Expected finite vertices and int32 triangle indices");
        Mesh mesh;
        for (Eigen::Index i=0;i<vertices.rows();++i)
            mesh.add_vertex(Point(vertices(i,0),vertices(i,1),vertices(i,2)));
        for (Eigen::Index i=0;i<faces.rows();++i) {
            if ((faces.row(i).array()<0).any() || (faces.row(i).array()>=vertices.rows()).any())
                throw std::invalid_argument("Face index out of range");
            const Mesh::Vertex_index a(faces(i,0)),b(faces(i,1)),c(faces(i,2));
            if (CGAL::collinear(mesh.point(a),mesh.point(b),mesh.point(c)) ||
                mesh.add_face(a,b,c)==Mesh::null_face())
                throw std::invalid_argument("Expected a nondegenerate triangle mesh with consistent winding");
        }
        std::vector<Mesh::Halfedge_index> nonmanifold;
        PMP::non_manifold_vertices(mesh,std::back_inserter(nonmanifold));
        if (!nonmanifold.empty())
            throw std::invalid_argument("Nonmanifold vertex in cutting input");
        if (!allow_self_intersection && !mesh.is_empty() && PMP::does_self_intersect(mesh))
            throw std::invalid_argument("Self-intersection in cutting input");
        return mesh;
    }

    static void require_volume(const Mesh& mesh)
    {
        if (mesh.number_of_faces()==0 || !CGAL::is_closed(mesh) || !PMP::does_bound_a_volume(mesh))
            throw std::invalid_argument("Expected a closed mesh that bounds an oriented volume");
    }

    static void require_supporting_planes(const Mesh& mesh)
    {
        require_volume(mesh);
        if (!PMP::is_outward_oriented(mesh) ||
            mesh.number_of_faces()>12'000'000/std::max<std::size_t>(1,mesh.number_of_vertices()))
            throw std::invalid_argument("Convex plane clipping needs outward winding and a bounded certificate size");
        for (auto f:mesh.faces()) {
            const auto h=mesh.halfedge(f);
            const Point& a=mesh.point(mesh.source(h));
            const Point& b=mesh.point(mesh.target(h));
            const Point& c=mesh.point(mesh.target(mesh.next(h)));
            for (auto v:mesh.vertices()) {
                if (CGAL::orientation(a,b,c,mesh.point(v))==CGAL::POSITIVE)
                    throw std::invalid_argument("Convex plane clipping requires a convex mesh");
            }
        }
    }

    static Result pack(Mesh& mesh,bool cap)
    {
        std::vector<Mesh::Vertex_index> isolated;
        for (auto v:mesh.vertices()) if (mesh.is_isolated(v)) isolated.push_back(v);
        for (auto v:isolated) mesh.remove_vertex(v);
        mesh.collect_garbage();
        if (!CGAL::is_valid_polygon_mesh(mesh))
            throw std::runtime_error("CGAL returned invalid cut mesh connectivity");
        if (cap && mesh.number_of_faces()!=0 && !CGAL::is_closed(mesh))
            throw std::runtime_error("CGAL did not close the clipped volume");
        if (mesh.number_of_vertices()>limit || mesh.number_of_faces()>=limit)
            throw std::runtime_error("Cut mesh exceeded int32 output capacity");
        D vertices(mesh.number_of_vertices(),3);
        for (auto v:mesh.vertices()) {
            const auto& p=mesh.point(v);
            vertices.row(v.idx())<<CGAL::to_double(p.x()),CGAL::to_double(p.y()),CGAL::to_double(p.z());
        }
        if (!vertices.allFinite()) throw std::runtime_error("Cut mesh coordinates cannot be exported");
        std::vector<int> indices;
        Eigen::VectorXi offsets(mesh.number_of_faces()+1);
        offsets(0)=0;
        Eigen::Index row=0;
        for (auto f:mesh.faces()) {
            const auto before=indices.size();
            for (auto v:CGAL::vertices_around_face(mesh.halfedge(f),mesh)) {
                if (indices.size()>=limit) throw std::runtime_error("Cut mesh exceeded int32 offset capacity");
                indices.push_back(static_cast<int>(v.idx()));
            }
            const auto size=indices.size()-before;
            const auto point=[&](std::size_t pos) {
                const auto r=vertices.row(indices[pos]);
                return compas::Point(r[0],r[1],r[2]);
            };
            if (size<3 || (size==3 && CGAL::collinear(point(before),point(before+1),point(before+2))))
                throw std::runtime_error("A cut face collapses after coordinate conversion");
            ++row;
            offsets(row)=static_cast<int>(indices.size());
        }
        Eigen::VectorXi corners(indices.size());
        for (Eigen::Index i=0;i<corners.size();++i) corners(i)=indices[i];
        return {std::move(vertices),std::move(offsets),std::move(corners)};
    }
};

} // namespace
