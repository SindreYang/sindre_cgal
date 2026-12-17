// 原生闭壳方向、可反转分量和体域分解。守卫 6.2.1 已知的错误回传分支。
#include "repair_modes_contract.h"
#include <CGAL/Polygon_mesh_processing/connected_components.h>
#include <CGAL/Polygon_mesh_processing/orientation.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <nanobind/stl/vector.h>
#include <boost/ref.hpp>
#include <set>

namespace {
using namespace repair_mode;

Mesh closed_mesh(VRef v,FRef f)
{
    auto m=surface(v,f);
    if (!m.number_of_faces() || !CGAL::is_closed(m))
        throw std::invalid_argument("Expected a nonempty closed mesh");
    for (auto v:m.vertices()) if (m.is_isolated(v))
        throw std::invalid_argument("Closed mesh cannot contain an isolated vertex");
    require_manifold(m);
    return m;
}

I orient_shells(VRef v,FRef f,bool outward,bool nested)
{
    auto m=closed_mesh(v,f);
    if (PMP::does_self_intersect(m))
        throw std::invalid_argument("Shell orientation requires a non-intersecting closed mesh");
    const auto np=CGAL::parameters::outward_orientation(outward);
    if (nested) PMP::orient_to_bound_a_volume(m,np);
    else PMP::orient(m,np);
    return oriented_faces(m,f);
}

using ShellMap=Mesh::Property_map<F,std::size_t>;
IDs outward_flags(const Mesh& m,const ShellMap& ids)
{
    std::vector<Mesh> pieces;
    PMP::split_connected_components(m,pieces,CGAL::parameters::face_patch_map(ids));
    IDs result(pieces.size());
    for (std::size_t i=0;i<pieces.size();++i) {
        if (!pieces[i].number_of_faces() || !CGAL::is_closed(pieces[i]))
            throw std::runtime_error("CGAL failed to separate a closed shell");
        result(i)=PMP::is_outward_oriented(pieces[i]) ? 1 : 0;
    }
    return result;
}

std::tuple<IDs,IDs> shell_outward(VRef v,FRef f)
{
    auto m=closed_mesh(v,f);
    if (PMP::does_self_intersect(m))
        throw std::invalid_argument("Shell orientation query requires a non-intersecting mesh");
    auto labels=m.add_property_map<F,std::size_t>("f:shell_outward",0).first;
    const auto n=PMP::connected_components(m,labels);
    const auto outward=outward_flags(m,labels);
    if (std::size_t(outward.size())!=n) throw std::runtime_error("CGAL returned inconsistent shell labels");
    IDs rows(f.rows());
    for (auto face:m.faces()) rows(face.idx())=static_cast<int>(labels[face]);
    return {std::move(rows),outward};
}

I reverse_faces(VRef v,FRef f,const IDs& ids)
{
    auto m=surface(v,f);
    require_manifold(m);
    auto map=m.add_property_map<F,std::size_t>("f:reverse_component",0).first;
    const auto count=PMP::connected_components(m,map);
    std::vector<std::size_t> full(count,0),selected_counts(count,0);
    for (auto face:m.faces()) ++full[map[face]];
    std::set<F> selected;
    for (Eigen::Index i=0;i<ids.size();++i) {
        const int row=ids(i);
        if (row<0 || row>=f.rows() || !selected.emplace(row).second)
            throw std::invalid_argument("Invalid or repeated selected face");
        ++selected_counts[map[F(row)]];
    }
    for (std::size_t k=0;k<count;++k)
        if (selected_counts[k] && selected_counts[k]!=full[k])
            throw std::invalid_argument("Reverse selection must contain whole connected components");
    PMP::reverse_face_orientations(selected,m);
    if (!CGAL::is_valid_polygon_mesh(m))
        throw std::runtime_error("Reversal returned invalid mesh topology");
    return oriented_faces(m,f);
}

std::tuple<D,I> reversible(VRef v,FRef f,int max_faces)
{
    if (max_faces<0) throw std::invalid_argument("Maximum reversible face count must be non-negative");
    auto m=surface(v,f);
    require_manifold(m);
    if (m.number_of_faces())
        PMP::merge_reversible_connected_components(m,CGAL::parameters::maximum_number_of_faces(std::size_t(max_faces)));
    if (m.number_of_faces()!=std::size_t(f.rows())) throw std::runtime_error("Reversible stitching changed face count");
    require_manifold(m);
    return compact_surface(m);
}

template<class Vec>
IDs integer_output(const Vec& values)
{
    IDs result(values.size());
    for (std::size_t i=0;i<values.size();++i) {
        if (std::size_t(values[i])>std::size_t(index_max))
            throw std::runtime_error("Invalid native diagnostic index");
        result(i)=static_cast<int>(values[i]);
    }
    return result;
}

struct Native_volumes {
    std::vector<std::size_t> levels, volume;
    std::vector<std::vector<std::size_t>> parents;
    std::vector<bool> outward;
    std::vector<PMP::Volume_error_code> codes;
    std::vector<std::pair<std::size_t,std::size_t>> intersections;
    std::size_t count=0;

    void run(const Mesh& m,const ShellMap& labels,const ShellMap& output,bool use_orientation,bool check)
    {
        const auto args=CGAL::parameters::do_orientation_tests(use_orientation).do_self_intersection_tests(check)
            .face_connected_component_map(labels).connected_component_id_to_volume_id(boost::ref(volume))
            .volume_inclusions(boost::ref(parents)).nesting_levels(boost::ref(levels)).error_codes(boost::ref(codes))
            .is_cc_outward_oriented(boost::ref(outward))
            .intersecting_volume_pairs_output_iterator(std::back_inserter(intersections));
        count=PMP::volume_connected_components(m,output,args);
    }
};

using Volumes=std::tuple<IDs,IDs,IDs,IDs,std::vector<IDs>,IDs,IDs,I>;
Volumes volume_components(VRef v,FRef f,bool use_orientation,bool check)
{
    auto m=closed_mesh(v,f);
    auto labels=m.add_property_map<F,std::size_t>("f:surface_component",0).first;
    auto output=m.add_property_map<F,std::size_t>("f:volume_classification",std::size_t(-1)).first;
    const std::size_t total=PMP::connected_components(m,labels);

    std::vector<std::pair<F,F>> hits;
    PMP::self_intersections(m,std::back_inserter(hits));
    if (!check && !hits.empty())
        throw std::invalid_argument("Intersection diagnostics must be requested for intersecting shells");
    if (!hits.empty()) {
        bool self=false,cross=false;
        for (const auto& [a,b]:hits) {
            self|=labels[a]==labels[b];
            cross|=labels[a]!=labels[b];
        }
        // 交叉且嵌套或混有自交会触及 CGAL 6.2.1 有缺陷的多重归类；
        // 不把无法保证的回传误报为有效。单壳自交、两壳互交各自仍可诊断。
        if ((self && total!=1) || (cross && total!=2))
            throw std::invalid_argument("Mixed or nested intersection diagnostics are unsupported");
        if (cross && use_orientation) {
            const auto flags=outward_flags(m,labels);
            if (flags.size()!=2 || flags.minCoeff()!=1)
                throw std::invalid_argument("Intersecting inward shells require respect_orientation=False");
        }
    }

    if (use_orientation && hits.empty() && total>1 && !PMP::does_bound_a_volume(m)) {
        Native_volumes topology;
        topology.run(m,labels,output,false,false);
        if (topology.levels.size()!=total)
            throw std::runtime_error("Missing native nesting levels");
        const auto outward=outward_flags(m,labels);
        bool nested=false,all_top_inward=true;
        for (std::size_t i=0;i<total;++i) {
            if (topology.levels[i]>1)
                throw std::invalid_argument("Incompatible multi-level shell orientation is unsupported");
            if (topology.levels[i]) nested=true;
            else if (outward(i)) all_top_inward=false;
        }
        if (nested && all_top_inward)
            throw std::invalid_argument("Incompatible nested inward shell orientation is unsupported");
    }

    Native_volumes result;
    result.run(m,labels,output,use_orientation,check);
    if (!result.count || result.count!=result.codes.size() || result.volume.size()!=total ||
        result.levels.size()!=total || result.parents.size()!=total)
        throw std::runtime_error("CGAL did not return a complete volume decomposition");
    IDs rows(f.rows()),shells(f.rows());
    for (auto face:m.faces()) {
        if (labels[face]>=total || output[face]>=result.count)
            throw std::runtime_error("CGAL returned an invalid volume label");
        rows(face.idx())=static_cast<int>(output[face]);
        shells(face.idx())=static_cast<int>(labels[face]);
    }
    std::vector<IDs> parents;
    for (const auto& row:result.parents) parents.push_back(integer_output(row));
    I pairs(result.intersections.size(),2);
    for (std::size_t i=0;i<result.intersections.size();++i)
        pairs.row(i)<<result.intersections[i].first,result.intersections[i].second;
    // 原生数组为空时保留缺失状态，不推断未知 shell 的方向。
    return {std::move(rows),std::move(shells),integer_output(result.volume),integer_output(result.levels),
            std::move(parents),integer_output(result.outward),integer_output(result.codes),std::move(pairs)};
}
}

void bind_repair_orientation_modes(nb::module_& m)
{
    m.def("orient_mesh_shells",&orient_shells,nb::call_guard<nb::gil_scoped_release>());
    m.def("get_mesh_shell_orientations",&shell_outward,nb::call_guard<nb::gil_scoped_release>());
    m.def("reverse_selected_mesh_faces",&reverse_faces,nb::call_guard<nb::gil_scoped_release>());
    m.def("merge_reversible_components",&reversible,nb::call_guard<nb::gil_scoped_release>());
    m.def("volume_components",&volume_components,nb::call_guard<nb::gil_scoped_release>());
}
