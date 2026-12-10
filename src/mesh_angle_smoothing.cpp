// CGAL 三角面角度平滑，固定所有拓扑与原始边界。
#include "checked_mesh_query.h"
#include <CGAL/Polygon_mesh_processing/angle_and_area_smoothing.h>
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <set>
#include <stdexcept>

namespace {
using mesh_query::Mesh;
using mesh_query::VRef;
using mesh_query::FRef;
using Point=compas::Point;
using Matrix=compas::RowMatrixXd;
using Vec=Eigen::Vector3d;
namespace PMP=CGAL::Polygon_mesh_processing;

bool same_cyclic_order(const std::array<int,3>& current,FRef faces,Eigen::Index row)
{
    for (int offset=0;offset<3;++offset)
        if (current[0]==faces(row,offset%3) && current[1]==faces(row,(offset+1)%3)
            && current[2]==faces(row,(offset+2)%3))
            return true;
    return false;
}

double min_angle(const Matrix& vertices,FRef faces,const Matrix* reference)
{
    double angle=CGAL_PI;
    for (Eigen::Index i=0;i<faces.rows();++i) {
        const int a=faces(i,0),b=faces(i,1),c=faces(i,2);
        const Vec u=vertices.row(b)-vertices.row(a), v=vertices.row(c)-vertices.row(a);
        const Vec norm=u.cross(v);
        const double area2=norm.stableNorm();
        if (!(area2>std::sqrt((std::numeric_limits<double>::min)())) || !std::isfinite(area2))
            throw std::runtime_error("A mesh triangle is degenerate at the smoothing scale");
        if (reference) {
            const Vec x=reference->row(b)-reference->row(a),y=reference->row(c)-reference->row(a);
            const Vec old=x.cross(y);
            if ((norm/area2).dot(old/old.stableNorm())<=0.)
                throw std::runtime_error("CGAL angle smoothing reversed a triangle");
        }
        angle=(std::min)({angle,std::atan2(area2,u.dot(v)),std::atan2(area2,(-u).dot(v-u)),
                                std::atan2(area2,(-v).dot(u-v))});
    }
    return angle;
}

Matrix smooth(VRef vertices,FRef faces,Eigen::Ref<const Eigen::VectorXi> pinned_ids,
              FRef constrained_edges,int iterations,bool project)
{
    if (iterations<1 || iterations>2048 || faces.rows()==0 || constrained_edges.cols()!=2)
        throw std::invalid_argument("Expected a nonempty triangle mesh, (E,2) constrained edges and 1..2048 iterations");
    auto mesh=mesh_query::make_query_mesh(vertices,faces);
    for (auto v:mesh.vertices())
        if (mesh.halfedge(v)==Mesh::null_halfedge())
            throw std::invalid_argument("Angle smoothing requires no isolated vertices");
    std::vector<Mesh::Halfedge_index> umbrellas;
    PMP::non_manifold_vertices(mesh,std::back_inserter(umbrellas));
    if (!umbrellas.empty() || PMP::does_self_intersect(mesh))
        throw std::invalid_argument("Angle smoothing requires a manifold surface without self-intersections");

    auto pins=mesh.add_property_map<Mesh::Vertex_index,bool>("v:angle_fixed",false).first;
    auto edge_map=mesh.add_property_map<Mesh::Edge_index,bool>("e:angle_fixed",false).first;
    const auto pin_edge=[&](Mesh::Halfedge_index h) {
        edge_map[mesh.edge(h)]=true;
        pins[mesh.source(h)]=true;
        pins[mesh.target(h)]=true;
    };
    for (auto e:mesh.edges()) {
        if (CGAL::is_border_edge(mesh.halfedge(e),mesh))
            pin_edge(mesh.halfedge(e));
    }
    for (Eigen::Index i=0;i<pinned_ids.size();++i) {
        if (pinned_ids(i)<0 || pinned_ids(i)>=vertices.rows())
            throw std::invalid_argument("Pinned vertex index is out of range");
        pins[Mesh::Vertex_index(pinned_ids(i))]=true;
    }
    for (Eigen::Index i=0;i<constrained_edges.rows();++i) {
        const int a=constrained_edges(i,0), b=constrained_edges(i,1);
        if (a<0 || a>=vertices.rows() || b<0 || b>=vertices.rows() || a==b)
            throw std::invalid_argument("Invalid constrained edge endpoints");
        const auto h=mesh.halfedge(Mesh::Vertex_index(a),Mesh::Vertex_index(b));
        if (h==Mesh::null_halfedge())
            throw std::invalid_argument("A constrained edge does not exist in the mesh");
        pin_edge(h);
    }

    const Vec lo=vertices.colwise().minCoeff(),hi=vertices.colwise().maxCoeff(),
              span=hi-lo,center=lo+span/2;
    const double scale=span.maxCoeff();
    if (!(scale>0.) || !span.allFinite())
        throw std::invalid_argument("Angle smoothing scale cannot be represented");
    Matrix in(vertices.rows(),3);
    std::set<Point> unique;
    for (auto v:mesh.vertices()) {
        const Vec p=(vertices.row(v.idx()).transpose()-center)/scale;
        const Point q(p.x(),p.y(),p.z());
        if (!unique.insert(q).second)
            throw std::invalid_argument("Angle smoothing vertices coincide at the common scale");
        mesh.point(v)=q;
        in.row(v.idx())=p;
    }
    const double before=min_angle(in,faces,nullptr);
    PMP::angle_and_area_smoothing(mesh,CGAL::parameters::number_of_iterations(static_cast<unsigned int>(iterations))
        .vertex_is_constrained_map(pins).edge_is_constrained_map(edge_map).use_area_smoothing(false)
        .use_angle_smoothing(true).use_Delaunay_flips(false).use_safety_constraints(true).do_project(project));

    if (mesh.number_of_vertices()!=static_cast<std::size_t>(vertices.rows())
        || mesh.number_of_faces()!=static_cast<std::size_t>(faces.rows()))
        throw std::runtime_error("Angle smoothing changed mesh topology");
    for (auto f:mesh.faces()) {
        const auto h=mesh.halfedge(f);
        const std::array<int,3> current{static_cast<int>(mesh.source(h).idx()),
                                        static_cast<int>(mesh.target(h).idx()),
                                        static_cast<int>(mesh.target(mesh.next(h)).idx())};
        if (f.idx()>=static_cast<std::size_t>(faces.rows()) || !same_cyclic_order(current,faces,f.idx()))
            throw std::runtime_error("Angle smoothing changed original face indices");
    }
    Matrix output=vertices;
    for (auto v:mesh.vertices()) {
        const auto& p=mesh.point(v);
        const auto i=v.idx();
        const Vec row(p.x(),p.y(),p.z());
        if ((row.array()==in.row(i).transpose().array()).all())
            continue;
        if (pins[v])
            throw std::runtime_error("Angle smoothing moved a constrained vertex");
        output.row(i)=scale*row+center;
    }
    if (!output.allFinite())
        throw std::runtime_error("Angle smoothing coordinates exceed float64 range");
    const auto actual=mesh_query::make_query_mesh(output,faces);
    if (PMP::does_self_intersect(actual))
        throw std::runtime_error("Angle smoothing introduced self-intersections");
    const Matrix normalized=(output.rowwise()-center.transpose())/scale;
    if (min_angle(normalized,faces,&in)+1e-10<before)
        throw std::runtime_error("Angle smoothing reduced the global minimum triangle angle");
    return output;
}
}

NB_MODULE(_mesh_angle_smoothing,m)
{
    m.def("smooth",&smooth,nb::call_guard<nb::gil_scoped_release>());
}
