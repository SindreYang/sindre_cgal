// CGAL PMP 约束面连通分量、加权筛选和特征顶点的原始片区集合。
#include "checked_mesh_query.h"
#include <CGAL/Polygon_mesh_processing/connected_components.h>
#include <CGAL/Polygon_mesh_processing/detect_features.h>
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <nanobind/stl/vector.h>
#include <algorithm>
#include <cmath>
#include <iterator>
#include <set>

namespace {
using namespace mesh_query;
namespace PMP=CGAL::Polygon_mesh_processing;
using F=Mesh::Face_index;
using V=Mesh::Vertex_index;
using E=Mesh::Edge_index;
using H=Mesh::Halfedge_index;
using I=compas::RowMatrixXi;
using D=compas::RowMatrixXd;
using IDs=Eigen::VectorXi;
using Weights=Eigen::VectorXd;
using Mask=Mesh::Property_map<E,bool>;
constexpr auto int_limit=(std::numeric_limits<int>::max)();

Mesh input_mesh(VRef v,FRef f)
{
    if (f.rows()>int_limit/3)
        throw std::invalid_argument("Face count exceeds mesh capacity");
    return make_query_mesh(v,f);
}

Mask edge_mask(Mesh& mesh,FRef edges,double angle)
{
    if (edges.cols()!=2 || !std::isfinite(angle) || (angle!=-1. && (angle<0. || angle>180.)))
        throw std::invalid_argument("Expected (K,2) edges and an angle in [0,180]");
    auto flag=mesh.add_property_map<E,bool>("e:component_barrier",false).first;
    if (angle>=0.) PMP::detect_sharp_edges(mesh,angle,flag);
    for (Eigen::Index i=0;i<edges.rows();++i) {
        const int a=edges(i,0), b=edges(i,1);
        if (a<0 || b<0 || a==b || std::size_t(a)>=mesh.number_of_vertices()
            || std::size_t(b)>=mesh.number_of_vertices())
            throw std::invalid_argument("Invalid edge vertex row");
        const auto h=mesh.halfedge(V(a),V(b));
        if (h==Mesh::null_halfedge())
            throw std::invalid_argument("Constraint or feature edge does not exist");
        flag[mesh.edge(h)]=true;
    }
    return flag;
}

void require_manifold(const Mesh& mesh)
{
    std::vector<H> bad;
    PMP::non_manifold_vertices(mesh,std::back_inserter(bad));
    if (!bad.empty())
        throw std::invalid_argument("Connected-component output or input has a nonmanifold vertex fan");
}

// 原顶点顺序与原面绕序不依赖 Surface_mesh 在删除后的垃圾回收。
using Part=std::tuple<D,I,IDs,IDs>;
Part export_rows(VRef v,FRef f,const std::vector<int>& face_ids)
{
    std::vector<int> used;
    used.reserve(3*face_ids.size());
    for (int row:face_ids) for (int j=0;j<3;++j) used.push_back(f(row,j));
    std::sort(used.begin(),used.end());
    used.erase(std::unique(used.begin(),used.end()),used.end());
    D out_v(used.size(),3);
    I out_f(face_ids.size(),3);
    IDs vertex_rows(used.size()),face_rows(face_ids.size());
    for (std::size_t i=0;i<used.size();++i) {
        vertex_rows(i)=used[i];
        out_v.row(i)=v.row(used[i]);
    }
    for (std::size_t i=0;i<face_ids.size();++i) {
        face_rows(i)=face_ids[i];
        for (int j=0;j<3;++j)
            out_f(i,j)=static_cast<int>(std::lower_bound(used.begin(),used.end(),f(face_ids[i],j))-used.begin());
    }
    return {std::move(out_v),std::move(out_f),std::move(vertex_rows),std::move(face_rows)};
}

IDs labels(VRef v,FRef f,FRef barriers,double angle)
{
    auto mesh=input_mesh(v,f);
    const auto flag=edge_mask(mesh,barriers,angle);
    auto id=mesh.add_property_map<F,std::size_t>("f:component",0).first;
    PMP::connected_components(mesh,id,CGAL::parameters::edge_is_constrained_map(flag));
    IDs result(f.rows());
    for (auto face:mesh.faces()) result(face.idx())=static_cast<int>(id[face]);
    return result;
}

// mode 0/1：明确分量/种子；2/3：最大 K/最小规模。输出原顶点与面行的出处。
std::tuple<D,I,IDs,IDs,IDs> filter(VRef v,FRef f,FRef barriers,double angle,const IDs& selection,
                                   int mode,bool invert,int k,double threshold,const Weights& weights,bool dry)
{
    if (mode<0 || mode>3 || (invert && mode>=2) || k<0 || !std::isfinite(threshold) || threshold<0.
        || (weights.size() && (mode<2 || weights.size()!=f.rows() || !weights.allFinite() || (weights.array()<0.).any())))
        throw std::invalid_argument("Invalid component selection or face weights");
    auto mesh=input_mesh(v,f);
    const auto constrained=edge_mask(mesh,barriers,angle);
    auto id=mesh.add_property_map<F,std::size_t>("f:component",0).first;
    const auto np=CGAL::parameters::edge_is_constrained_map(constrained);
    const std::size_t count=PMP::connected_components(mesh,id,np);
    std::vector<bool> keep(count,false);
    std::vector<std::size_t> selected;
    std::vector<F> preview;

    if (mode>=2) {
        auto face_size=mesh.add_property_map<F,double>("f:component_size",1.).first;
        double total=0.;
        for (auto face:mesh.faces()) {
            const double mass=weights.size() ? weights(face.idx()) : 1.;
            face_size[face]=mass;
            total+=mass;
        }
        if (!std::isfinite(total)) throw std::overflow_error("Component face weights exceed float64 range");
        const auto rank=np.face_size_map(face_size).dry_run(true).output_iterator(std::back_inserter(preview));
        if (mode==2 && k==0) {
            // 上游 K=0 分支先清空网格，忽略 dry_run。直接得到应删除的全部原行。
            for (auto face:mesh.faces()) preview.push_back(face);
        } else if (mode==2) {
            PMP::keep_largest_connected_components(mesh,static_cast<std::size_t>(k),rank);
        } else {
            PMP::keep_large_connected_components(mesh,threshold,rank);
        }
        std::fill(keep.begin(),keep.end(),true);
        for (auto face:preview) keep[id[face]]=false;
        for (std::size_t c=0;c<count;++c) if (keep[c]) selected.push_back(c);
    } else {
        for (Eigen::Index i=0;i<selection.size();++i) {
            const int value=selection(i);
            if (value<0 || std::size_t(value)>=(mode==0 ? count : mesh.number_of_faces()))
                throw std::invalid_argument("Component id or seed face row out of range");
            const auto c=mode==0 ? std::size_t(value) : id[F(value)];
            if (!keep[c]) selected.push_back(c);
            keep[c]=true;
        }
        if (invert) keep.flip();
    }

    std::vector<int> kept_rows,removed_rows;
    for (auto face:mesh.faces())
        (keep[id[face]] ? kept_rows : removed_rows).push_back(static_cast<int>(face.idx()));
    IDs removed(removed_rows.size());
    for (std::size_t i=0;i<removed_rows.size();++i) removed(i)=removed_rows[i];
    if (dry) return {D(0,3),I(0,3),IDs(0),IDs(0),std::move(removed)};

    // 在调用原生拓扑删除前验证当前网格和拟保留片区，避免非流形结果的未定义行为。
    require_manifold(mesh);
    auto [pv,pf,vertex_rows,face_rows]=export_rows(v,f,kept_rows);
    require_manifold(input_mesh(pv,pf));
    if (invert && !selected.empty()) {
        PMP::remove_connected_components(mesh,selected,id,np);
    } else {
        if (invert) for (std::size_t c=0;c<count;++c) selected.push_back(c);
        PMP::keep_connected_components(mesh,selected,id,np);
    }
    if (mesh.number_of_faces()!=kept_rows.size())
        throw std::runtime_error("CGAL kept an unexpected number of faces");
    for (auto face:mesh.faces())
        if (!std::binary_search(kept_rows.begin(),kept_rows.end(),static_cast<int>(face.idx())))
            throw std::runtime_error("CGAL kept an unexpected original face");
    if (!CGAL::is_valid_polygon_mesh(mesh))
        throw std::runtime_error("CGAL component selection produced invalid topology");

    return {std::move(pv),std::move(pf),std::move(vertex_rows),std::move(face_rows),std::move(removed)};
}

std::tuple<IDs,IDs> incident_patches(VRef v,FRef f,const IDs& face_ids,FRef features)
{
    auto mesh=input_mesh(v,f);
    if (face_ids.size()!=f.rows() || (face_ids.array()<0).any())
        throw std::invalid_argument("Expected a non-negative patch id per original face");
    require_manifold(mesh);
    const auto flag=edge_mask(mesh,features,-1.);
    auto patches=mesh.add_property_map<F,int>("f:feature_patch",0).first;
    auto per_vertex=mesh.add_property_map<V,std::set<int>>("v:incident_patches",{}).first;
    for (auto face:mesh.faces()) patches[face]=face_ids(face.idx());
    PMP::detect_vertex_incident_patches(mesh,patches,per_vertex,flag);
    std::vector<int> values;
    IDs offsets(v.rows()+1);
    offsets(0)=0;
    for (auto vertex:mesh.vertices()) {
        const auto& patches_here=per_vertex[vertex];
        if (patches_here.size()>std::size_t(int_limit)-values.size())
            throw std::overflow_error("Incident patches exceed 32-bit capacity");
        values.insert(values.end(),patches_here.begin(),patches_here.end());
        offsets(vertex.idx()+1)=static_cast<int>(values.size());
    }
    IDs result(values.size());
    std::copy(values.begin(),values.end(),result.data());
    return {std::move(offsets),std::move(result)};
}

using Submesh=std::tuple<D,I>;
std::vector<Submesh> split_patches(VRef v,FRef f,const IDs& face_ids)
{
    auto mesh=input_mesh(v,f);
    if (face_ids.size()!=f.rows() || (face_ids.array()<0).any())
        throw std::invalid_argument("Expected a non-negative patch id per original face");
    if (!face_ids.size()) return {};
    const auto slots=std::size_t(face_ids.maxCoeff())+1;
    if (slots>65'536 || slots*std::size_t(f.rows())>25'000'000)
        throw std::invalid_argument("Patch slots exceed the supported split workload");
    require_manifold(mesh);
    std::vector<std::vector<int>> rows(slots);
    auto map=mesh.add_property_map<F,std::size_t>("f:external_patch",0).first;
    for (auto face:mesh.faces()) {
        const auto value=std::size_t(face_ids(face.idx()));
        map[face]=value;
        rows[value].push_back(static_cast<int>(face.idx()));
    }
    // Face_filtered_graph 在孤立的多扇区上不能安全复制。先核对每个实际片区。
    for (const auto& faces:rows) {
        if (faces.empty()) continue;
        auto [sv,sf,vr,fr]=export_rows(v,f,faces);
        require_manifold(input_mesh(sv,sf));
    }
    std::vector<Mesh> pieces;
    PMP::split_connected_components(mesh,pieces,CGAL::parameters::face_patch_map(map));
    if (pieces.size()!=slots)
        throw std::runtime_error("CGAL returned unexpected patch slot count");
    std::vector<Submesh> result;
    result.reserve(slots);
    for (std::size_t i=0;i<slots;++i) {
        if (pieces[i].number_of_faces()!=rows[i].size())
            throw std::runtime_error("CGAL patch split did not preserve all faces");
        result.push_back(compas::mesh_to_vertices_and_faces(pieces[i]));
    }
    return result;
}
}

void bind_mesh_components(nb::module_& m)
{
    m.def("constrained_components",&labels,nb::call_guard<nb::gil_scoped_release>());
    m.def("filter_components",&filter,nb::call_guard<nb::gil_scoped_release>());
    m.def("incident_feature_patches",&incident_patches,nb::call_guard<nb::gil_scoped_release>());
    m.def("split_face_patches",&split_patches,nb::call_guard<nb::gil_scoped_release>());
}
