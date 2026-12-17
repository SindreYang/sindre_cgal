// 原生三角表面共细化与带非流形点面集回退的多结果布尔。
#include "mesh_cut_checks.h"
#include <CGAL/Polygon_mesh_processing/corefinement.h>
#include <array>
#include <optional>

namespace {
using EdgeMap=Mesh::Property_map<Mesh::Edge_index,bool>;
using Packed=std::tuple<D,I,I>;

I triangle_rows(const Eigen::VectorXi& offsets,const Eigen::VectorXi& ids)
{
    I cells(offsets.size()-1,3);
    for (Eigen::Index i=0;i<cells.rows();++i) {
        if (offsets(i+1)-offsets(i)!=3)
            throw std::runtime_error("CGAL did not return a triangle mesh");
        cells.row(i)<<ids(offsets(i)),ids(offsets(i)+1),ids(offsets(i)+2);
    }
    return cells;
}

I get_marked_edges(const Mesh& mesh,const EdgeMap& marks)
{
    I rows(std::count_if(mesh.edges().begin(),mesh.edges().end(),
                         [&](auto e){return get(marks,e);}),2);
    Eigen::Index i=0;
    for (auto e:mesh.edges()) if (get(marks,e)) {
        const auto h=mesh.halfedge(e);
        rows.row(i++)<<static_cast<int>(mesh.source(h).idx()),static_cast<int>(mesh.target(h).idx());
    }
    return rows;
}

EdgeMap set_marks(Mesh& mesh,Faces edges)
{
    if (edges.cols()!=2 || (edges.array()<0).any() || (edges.array()>=mesh.number_of_vertices()).any())
        throw std::invalid_argument("Constraint edges must contain input vertex pairs");
    auto flags=mesh.add_property_map<Mesh::Edge_index,bool>("e:constraint",false).first;
    for (Eigen::Index i=0;i<edges.rows();++i) {
        const auto h=mesh.halfedge(Mesh::Vertex_index(edges(i,0)),Mesh::Vertex_index(edges(i,1)));
        if (h==Mesh::null_halfedge())
            throw std::invalid_argument("Constraint is not an edge of the input mesh");
        put(flags,mesh.edge(h),true);
    }
    return flags;
}

Packed get_refined(Mesh& mesh,EdgeMap flags)
{
    auto [v,offsets,ids]=CutMesh::pack(mesh,false);
    return {std::move(v),triangle_rows(offsets,ids),get_marked_edges(mesh,flags)};
}

std::tuple<Packed,Packed> corefine(
    Vertices va,Faces fa,Vertices vb,Faces fb,Faces ea,Faces eb,int mode)
{
    if (mode<0 || mode>2)
        throw std::invalid_argument("Expected both, first, or second");
    auto a=CutMesh::from_triangles(va,fa);
    auto b=CutMesh::from_triangles(vb,fb);
    const auto ea_map=set_marks(a,ea),eb_map=set_marks(b,eb);
    if (a.number_of_faces()!=0 && b.number_of_faces()!=0)
        PMP::corefine(a,b,params::edge_is_constrained_map(ea_map).do_not_modify(mode==2)
                               .throw_on_self_intersection(true),
                         params::edge_is_constrained_map(eb_map).do_not_modify(mode==1));
    Packed left=mode==2?Packed(D(va),I(fa),I(ea)):get_refined(a,ea_map);
    Packed right=mode==1?Packed(D(vb),I(fb),I(eb)):get_refined(b,eb_map);
    return {std::move(left),std::move(right)};
}

std::pair<D,I> collect_soup(const std::vector<Point>& p,const std::vector<std::vector<std::size_t>>& polygons)
{
    if (p.size()>CutMesh::limit || polygons.size()>CutMesh::limit)
        throw std::runtime_error("Boolean soup exceeded int32");
    D vertices(p.size(),3);
    I faces(polygons.size(),3);
    for (std::size_t i=0;i<p.size();++i)
        vertices.row(i)<<CGAL::to_double(p[i].x()),CGAL::to_double(p[i].y()),CGAL::to_double(p[i].z());
    for (std::size_t i=0;i<polygons.size();++i) {
        const auto& row=polygons[i];
        if (row.size()!=3 || std::any_of(row.begin(),row.end(),[&](auto j){return j>=p.size();}))
            throw std::runtime_error("Invalid triangle index in native boolean soup");
        faces.row(i)<<static_cast<int>(row[0]),static_cast<int>(row[1]),static_cast<int>(row[2]);
    }
    if (!vertices.allFinite()) throw std::runtime_error("Boolean soup coordinates cannot be exported");
    return {std::move(vertices),std::move(faces)};
}

nb::dict boolean_soup(Vertices va,Faces fa,Vertices vb,Faces fb,unsigned flags)
{
    if (flags==0 || flags>=16) throw std::invalid_argument("Expected at least one of the four Boolean outputs");
    auto a=CutMesh::from_triangles(va,fa);
    auto b=CutMesh::from_triangles(vb,fb);
    CutMesh::require_volume(a);
    CutMesh::require_volume(b);
    std::array<Mesh,4> work;
    std::array<std::optional<Mesh*>,4> output;
    for (int i=0;i<4;++i) if (flags&(1u<<i)) output[i]=&work[i];
    PMP::Corefinement::Non_manifold_output_visitor<Mesh> visitor(a,b);
    const auto states=PMP::corefine_and_compute_boolean_operations(
        a,b,output,params::visitor(visitor).throw_on_self_intersection(true));
    nb::dict products;
    for (int i=0;i<4;++i) {
        if (!output[i]) continue;
        D v;
        I f;
        if (states[i]) {
            auto [points,offsets,indices]=CutMesh::pack(work[i],true);
            v=std::move(points);
            f=triangle_rows(offsets,indices);
        } else {
            std::vector<Point> points;
            std::vector<std::vector<std::size_t>> polygons;
            switch(i) {
                case 0: visitor.extract_union(points,polygons);break;
                case 1: visitor.extract_intersection(points,polygons);break;
                case 2: visitor.extract_tm1_minus_tm2(points,polygons);break;
                case 3: visitor.extract_tm2_minus_tm1(points,polygons);break;
            }
            std::tie(v,f)=collect_soup(points,polygons);
        }
        products[nb::int_(i)]=nb::make_tuple(states[i],v,f);
    }
    return products;
}
} // namespace

NB_MODULE(_mesh_refinement_modes,m)
{
    m.def("corefine",&corefine);
    m.def("boolean_soup",&boolean_soup);
}
