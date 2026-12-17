// PMP 原生边界缝合、退化拓扑修复、非流形代表半边及顶点复制。
#include "repair_modes_contract.h"
#include <CGAL/Polygon_mesh_processing/repair_degeneracies.h>
#include <CGAL/Polygon_mesh_processing/stitch_borders.h>
#include <CGAL/boost/graph/border.h>
#include <nanobind/stl/vector.h>
#include <set>

namespace {
using namespace repair_mode;
using MeshResult=std::tuple<D,I,std::size_t>;

H boundary(Mesh& m,int a,int b)
{
    const H h=halfedge(m,a,b);
    if (m.is_border(h)) return h;
    const auto opposite=m.opposite(h);
    if (m.is_border(opposite)) return opposite;
    throw std::invalid_argument("Edge is not on a border");
}

MeshResult stitch(VRef v,FRef f,const IDs& selected,bool per_component)
{
    auto m=surface(v,f);
    require_manifold(m);
    std::size_t count=0;
    if (selected.size()==2) {
        count=PMP::stitch_boundary_cycle(boundary(m,selected(0),selected(1)),m);
    } else if (!selected.size()) {
        count=PMP::stitch_borders(m,CGAL::parameters::apply_per_connected_component(per_component));
    } else {
        throw std::invalid_argument("Expected one selected boundary edge, or no selector");
    }

    if (m.number_of_faces()!=std::size_t(f.rows())) throw std::runtime_error("Stitch changed face count");
    require_manifold(m);
    auto [out_v,out_f]=compact_surface(m);
    return {std::move(out_v),std::move(out_f),count};
}

std::tuple<D,I,bool> exact_repair(VRef v,FRef f,const IDs& faces,FRef edges,int mode)
{
    if (mode<0 || mode>2 || edges.cols()!=2)
        throw std::invalid_argument("Invalid degenerate geometry selection");
    auto m=surface(v,f,true);
    require_manifold(m);
    if ((mode==1 && !faces.size()) || (mode==2 && !edges.rows())) return {D(v),I(f),true};
    bool complete=true;
    if (mode==0) {
        if (m.number_of_faces()) complete=PMP::remove_degenerate_faces(m);
    } else if (mode==1) {
        std::set<F> selected;
        for (Eigen::Index i=0;i<faces.size();++i) {
            const int row=faces(i);
            if (row<0 || row>=f.rows() || !selected.emplace(row).second)
                throw std::invalid_argument("Invalid or repeated selected face");
        }
        if (!selected.empty()) complete=PMP::remove_degenerate_faces(selected,m);
    } else {
        std::set<E> selected;
        for (Eigen::Index i=0;i<edges.rows();++i)
            if (!selected.insert(m.edge(halfedge(m,edges(i,0),edges(i,1)))).second)
                throw std::invalid_argument("Repeated selected edge");
        if (!selected.empty()) complete=PMP::remove_degenerate_edges(selected,m);
    }
    require_manifold(m);
    auto [out_v,out_f]=compact_surface(m);
    return {std::move(out_v),std::move(out_f),complete};
}

I nonmanifold_vertices(VRef v,FRef f)
{
    const auto m=surface(v,f);
    std::vector<H> found;
    PMP::non_manifold_vertices(m,std::back_inserter(found));
    std::vector<std::array<int,3>> rows;
    for (auto h:found) {
        const auto face=m.face(h);
        rows.push_back({static_cast<int>(m.source(h).idx()),static_cast<int>(m.target(h).idx()),
                        face==Mesh::null_face() ? -1 : static_cast<int>(face.idx())});
    }
    std::sort(rows.begin(),rows.end());
    I out(rows.size(),3);
    for (std::size_t i=0;i<rows.size();++i) out.row(i)<<rows[i][0],rows[i][1],rows[i][2];
    return out;
}

bool nonmanifold_vertex(VRef v,FRef f,int row)
{
    const auto m=surface(v,f);
    if (row<0 || row>=v.rows()) throw std::invalid_argument("Vertex row out of range");
    return !m.is_isolated(V(row)) && PMP::is_non_manifold_vertex(V(row),m);
}

std::tuple<D,I,IDs,std::vector<IDs>,IDs> duplicate_nonmanifold(VRef v,FRef f,const IDs& user_locked)
{
    auto m=surface(v,f);
    auto lock=m.add_property_map<V,bool>("v:repair_constraint",false).first;
    for (Eigen::Index i=0;i<user_locked.size();++i) {
        const int row=user_locked(i);
        if (row<0 || row>=v.rows()) throw std::invalid_argument("Constrained vertex row out of range");
        lock[V(row)]=true;
    }
    std::vector<std::vector<V>> classes;
    const std::size_t n=PMP::duplicate_non_manifold_vertices(m,
        CGAL::parameters::vertex_is_constrained_map(lock).output_iterator(std::back_inserter(classes)));
    if (m.number_of_vertices()>std::size_t(index_max) || m.number_of_vertices()!=std::size_t(v.rows())+n ||
        m.number_of_faces()!=std::size_t(f.rows()))
        throw std::runtime_error("CGAL changed vertex or face cardinality unexpectedly");
    require_manifold(m);

    IDs from=IDs::Constant(m.number_of_vertices(),-1);
    for (Eigen::Index i=0;i<v.rows();++i) from(i)=static_cast<int>(i);
    std::vector<IDs> groups;
    for (const auto& copies:classes) {
        if (copies.empty() || copies[0].idx()>=std::size_t(v.rows()))
            throw std::runtime_error("Missing original nonmanifold vertex");
        IDs row(copies.size());
        for (std::size_t i=0;i<copies.size();++i) {
            const auto vertex=copies[i].idx();
            if (vertex>=std::size_t(from.size()) || !lock[copies[i]] ||
                (i && (vertex<std::size_t(v.rows()) || from(vertex)!=-1)))
                throw std::runtime_error("Invalid duplicate vertex group");
            from(vertex)=static_cast<int>(copies[0].idx());
            row(i)=static_cast<int>(vertex);
        }
        groups.push_back(std::move(row));
    }

    D vertices(m.number_of_vertices(),3);
    IDs constrained(m.number_of_vertices());
    for (auto vertex:m.vertices()) {
        const auto i=vertex.idx();
        const auto pos=m.point(vertex);
        if (from(i)<0 || pos!=Point(v(from(i),0),v(from(i),1),v(from(i),2)))
            throw std::runtime_error("CGAL changed original vertex coordinates");
        vertices.row(i)=v.row(from(i));
        constrained(i)=lock[vertex] ? 1 : 0;
    }
    I faces(f.rows(),3);
    for (auto face:m.faces()) {
        const auto h=m.halfedge(face);
        const std::array<V,3> row{m.source(h),m.target(h),m.target(m.next(h))};
        int anchor=-1;
        for (int i=0;i<3;++i) if (from(row[i].idx())==f(face.idx(),0)) anchor=i;
        if (anchor<0) throw std::runtime_error("Facet provenance is missing");
        for (int i=0;i<3;++i) {
            const auto vi=row[(anchor+i)%3].idx();
            if (from(vi)!=f(face.idx(),i))
                throw std::runtime_error("CGAL changed face orientation during vertex duplication");
            faces(face.idx(),i)=static_cast<int>(vi);
        }
    }

    return {std::move(vertices),std::move(faces),std::move(from),std::move(groups),std::move(constrained)};
}
}

void bind_repair_topology_modes(nb::module_& m)
{
    m.def("stitch_borders_auto",&stitch,nb::call_guard<nb::gil_scoped_release>());
    m.def("repair_exact_degenerate",&exact_repair,nb::call_guard<nb::gil_scoped_release>());
    m.def("nonmanifold_vertices",&nonmanifold_vertices,nb::call_guard<nb::gil_scoped_release>());
    m.def("nonmanifold_vertex",&nonmanifold_vertex,nb::call_guard<nb::gil_scoped_release>());
    m.def("duplicate_nonmanifold_vertices",&duplicate_nonmanifold,nb::call_guard<nb::gil_scoped_release>());
}
