#include "shape_region_points_common.h"
#include <CGAL/Polygon_2_algorithms.h>
#include <CGAL/Shape_detection/Region_growing/Polygon_mesh/Face_area_sorting.h>
#include <CGAL/Shape_detection/Region_growing/Polygon_mesh/Least_squares_plane_fit_region.h>
#include <CGAL/Shape_detection/Region_growing/Polygon_mesh/Least_squares_plane_fit_sorting.h>
#include <CGAL/Shape_detection/Region_growing/Polygon_mesh/One_ring_neighbor_query.h>
#include <CGAL/Shape_detection/Region_growing/Polygon_mesh/Plane_face_region.h>
#include <CGAL/Shape_detection/Region_growing/Polygon_mesh/Polyline_graph.h>
#include <CGAL/boost/graph/graph_traits_Surface_mesh.h>
#include <array>
#include <map>

namespace {
using namespace shape_regions;
namespace PM=CGAL::Shape_detection::Polygon_mesh;
using Mesh=compas::Mesh;
using Face=Mesh::Face_index;
using Edge=Mesh::Edge_index;
using Neighbors=PM::One_ring_neighbor_query<Mesh>;

Mesh make_mesh(Rows vertices,IRows offsets,IRows flat)
{
    if (vertices.cols()!=3 || vertices.rows()>max_index || !vertices.allFinite()
        || (vertices.size() && vertices.cwiseAbs().maxCoeff()>1e50)
        || offsets.cols()!=1 || offsets.rows()<1 || offsets.rows()>max_index
        || flat.cols()!=1 || flat.rows()>max_index/2 || offsets(0,0)!=0
        || offsets(offsets.rows()-1,0)!=flat.rows())
        throw std::invalid_argument("Invalid polygon mesh CSR connectivity or coordinates");
    Mesh mesh;
    for (Eigen::Index i=0;i<vertices.rows();++i)
        mesh.add_vertex(K::Point_3(vertices(i,0),vertices(i,1),vertices(i,2)));
    for (Eigen::Index j=0;j+1<offsets.rows();++j) {
        const int a=offsets(j,0),b=offsets(j+1,0);
        if (a<0 || b>flat.rows() || b<a || b-a<3)
            throw std::invalid_argument("A polygon has invalid offsets or fewer than three vertices");
        std::vector<Mesh::Vertex_index> ids;
        std::set<int> used;
        ids.reserve(b-a);
        for (int i=a;i<b;++i) {
            const int id=flat(i,0);
            if (id<0 || id>=vertices.rows() || !used.insert(id).second)
                throw std::invalid_argument("A polygon has a repeated or out-of-range vertex");
            ids.emplace_back(id);
        }
        const auto& p=mesh.point(ids[0]);
        const auto& q=mesh.point(ids[1]);
        if (p==q) throw std::invalid_argument("A polygon edge has zero geometric length");
        std::size_t i=2;
        while (i<ids.size() && CGAL::collinear(p,q,mesh.point(ids[i]))) ++i;
        if (i==ids.size()) throw std::invalid_argument("A polygon is collinear");
        const auto& r=mesh.point(ids[i]);
        const auto n=CGAL::cross_product(q-p,r-p);
        if (!(n.squared_length()>0.) || !std::isfinite(n.squared_length()))
            throw std::invalid_argument("A face normal is outside usable float64 range");
        if (ids.size()>3) {
            const K::Plane_3 support(p,q,r);
            std::vector<K::Point_2> projected;
            projected.reserve(ids.size());
            for (const auto& id:ids) {
                const auto& s=mesh.point(id);
                if (!CGAL::coplanar(p,q,r,s)) throw std::invalid_argument("Polygon faces must be planar");
                projected.push_back(support.to_2d(s));
            }
            if (!CGAL::is_simple_2(projected.begin(),projected.end(),K{}))
                throw std::invalid_argument("A face is not a simple polygon");
        }
        const Face face=mesh.add_face(ids);
        if (face==Mesh::null_face())
            throw std::invalid_argument("Faces cannot form a consistently oriented surface mesh");
        if (std::size_t(face.idx())!=std::size_t(j))
            throw std::runtime_error("Surface mesh changed original face IDs");
    }
    return mesh;
}

template<class Region, class Range>
Plain_result grow_mesh(Range& faces_,std::vector<Face>& order,Neighbors& neighbors,Region& region)
{
    using Detector=SD::Region_growing<Neighbors,Region>;
    Detector detector(faces_,order,neighbors,region);
    std::vector<typename Detector::Primitive_and_region> found;
    detector.detect(std::back_inserter(found));
    Index labels=Index::Constant(faces_.size(),-1);
    Matrix result(found.size(),4);
    for (std::size_t i=0;i<found.size();++i) {
        format_plane(result,i,found[i].first);
        for (const auto face:found[i].second) {
            const auto id=face.idx();
            if (id>=std::size_t(labels.size()) || labels(id)!=-1)
                throw std::runtime_error("CGAL assigned an invalid original face ID");
            labels(id)=static_cast<int>(i);
        }
    }
    if (!result.allFinite()) throw std::runtime_error("CGAL produced non-finite mesh plane coefficients");
    return {std::move(labels),std::move(result)};
}

Plain_result mesh_planes(Rows vertices,IRows offsets,IRows flat,Rows normals,double distance,
                         double angle,int minimum,bool seed_plane,int sort_mode)
{
    check_thresholds(distance,angle,minimum,1);
    auto mesh=make_mesh(vertices,offsets,flat);
    if (normals.cols()!=3 || (normals.rows() && std::size_t(normals.rows())!=mesh.number_of_faces())
        || !normals.allFinite() || (seed_plane && normals.rows()) || sort_mode<0 || sort_mode>2)
        throw std::invalid_argument("Invalid per-face normals, sort mode, or normals with seed-plane fit");
    auto faces_=faces(mesh);
    if (faces_.size()<std::size_t(minimum))
        return {Index::Constant(faces_.size(),-1),Matrix(0,4)};
    using LSQ=PM::Least_squares_plane_fit_region<K,Mesh>;
    using Seed=PM::Plane_face_region<K,Mesh>;
    Neighbors neighbors(mesh);
    std::vector<Face> order(faces_.begin(),faces_.end());
    if (sort_mode==1) {
        PM::Least_squares_plane_fit_sorting<K,Mesh,Neighbors> sorting(mesh,neighbors);
        sorting.sort();
        order.assign(sorting.ordered().begin(),sorting.ordered().end());
    } else if (sort_mode==2) {
        PM::Face_area_sorting<K,Mesh> sorting(mesh,neighbors);
        sorting.sort();
        order.assign(sorting.ordered().begin(),sorting.ordered().end());
    }
    const auto params=CGAL::parameters::maximum_distance(distance).maximum_angle(angle)
        .minimum_region_size(std::size_t(minimum));
    if (seed_plane) {
        Seed region(mesh,params);
        return grow_mesh(faces_,order,neighbors,region);
    }
    if (normals.rows()) {
        auto prop=mesh.add_property_map<Face,K::Vector_3>("f:caller_normal",CGAL::NULL_VECTOR).first;
        for (const Face f:faces_) {
            const auto i=f.idx();
            const double scale=normals.row(i).cwiseAbs().maxCoeff();
            if (scale==0.) throw std::invalid_argument("Face normals must be nonzero");
            const Eigen::RowVector3d u=(normals.row(i)/scale).normalized();
            prop[f]=K::Vector_3(u.x(),u.y(),u.z());
        }
        LSQ region(mesh,params.face_normal_map(prop));
        return grow_mesh(faces_,order,neighbors,region);
    }
    LSQ region(mesh,params);
    return grow_mesh(faces_,order,neighbors,region);
}

std::array<int,2> key(int a,int b){return {std::min(a,b),std::max(a,b)};}

Int get_boundary_edges(Rows vertices,IRows offsets,IRows flat,IRows labels,IRows endpoints,bool restricted)
{
    auto mesh=make_mesh(vertices,offsets,flat);
    if (labels.cols()!=1 || std::size_t(labels.rows())!=mesh.number_of_faces() || endpoints.cols()!=2)
        throw std::invalid_argument("Expected one label per face and Nx2 edge endpoint IDs");
    auto region=mesh.add_property_map<Face,std::size_t>("f:caller_region",std::size_t(-1)).first;
    for (const Face f:faces(mesh)) {
        const int label=labels(f.idx(),0);
        if (label<-1) throw std::invalid_argument("Region IDs must be nonnegative or -1 for unassigned");
        region[f]=label<0?std::size_t(-1):std::size_t(label);
    }
    if (mesh.is_empty() || !mesh.number_of_faces()) {
        if (endpoints.rows()) throw std::invalid_argument("There are no mesh edges to restrict");
        return Int(0,2);
    }

    using Graph=PM::Polyline_graph<Mesh>;
    std::vector<std::array<int,2>> found;
    const auto edge_key=[&](const Edge e) {
        return key(int(source(e,mesh).idx()),int(target(e,mesh).idx()));
    };
    if (restricted) {
        std::map<std::array<int,2>,Edge> all;
        for (const auto e:edges(mesh)) all.emplace(edge_key(e),e);
        std::set<std::array<int,2>> used;
        std::vector<Edge> allowed;
        for (Eigen::Index i=0;i<endpoints.rows();++i) {
            const auto k=key(endpoints(i,0),endpoints(i,1));
            auto it=all.find(k);
            if (it==all.end() || !used.insert(k).second)
                throw std::invalid_argument("Invalid or duplicate selected mesh edge");
            allowed.push_back(it->second);
        }
        if (allowed.empty()) return Int(0,2);
        Graph graph(mesh,allowed,region);
        for (const auto e:graph.segment_range()) found.push_back(edge_key(e));
    } else {
        Graph graph(mesh,region);
        for (const auto e:graph.segment_range()) found.push_back(edge_key(e));
    }
    std::sort(found.begin(),found.end());
    Int result(found.size(),2);
    for (std::size_t i=0;i<found.size();++i) result.row(i)<<found[i][0],found[i][1];
    return result;
}
}

void register_shape_regions_mesh(nb::module_& m)
{
    m.def("mesh_planes",&mesh_planes,nb::call_guard<nb::gil_scoped_release>());
    m.def("mesh_boundary_edges",&get_boundary_edges,nb::call_guard<nb::gil_scoped_release>());
}
