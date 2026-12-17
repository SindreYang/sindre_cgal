// PMP 可变多边形汤清理、允许复制的定向和参考面定向。
#include "repair_modes_contract.h"
#include "repair_soup.h"
#include <CGAL/Polygon_mesh_processing/orient_polygon_soup.h>
#include <CGAL/Polygon_mesh_processing/orient_polygon_soup_extension.h>
#include <CGAL/Polygon_mesh_processing/polygon_soup_to_polygon_mesh.h>
#include <CGAL/Polygon_mesh_processing/repair_polygon_soup.h>
#include <nanobind/stl/vector.h>
#include <numeric>

namespace {
using namespace repair_mode;
using sindre_repair::Points;
using sindre_repair::Triangles;

void check_triangle_geometry(const Points& v,const Triangles& faces,const char* message)
{
    for (const auto& f:faces)
        if (CGAL::collinear(v[f[0]],v[f[1]],v[f[2]])) throw std::invalid_argument(message);
}

I triangle_rows(const Triangles& f,std::size_t n)
{
    I out(f.size(),3);
    for (std::size_t i=0;i<f.size();++i) {
        if (f[i].size()!=3) throw std::runtime_error("CGAL changed triangle arity");
        for (int j=0;j<3;++j) {
            if (f[i][j]>=n || f[i][j]>std::size_t(index_max))
                throw std::runtime_error("CGAL generated invalid triangle row");
            out(i,j)=static_cast<int>(f[i][j]);
        }
    }
    return out;
}

D vertices(const Points& v)
{
    if (v.size()>std::size_t(index_max)) throw std::overflow_error("Polygon soup exceeds index capacity");
    D out(v.size(),3);
    for (std::size_t i=0;i<v.size();++i) out.row(i)<<v[i].x(),v[i].y(),v[i].z();
    if (!out.allFinite()) throw std::runtime_error("CGAL returned non-finite vertices");
    return out;
}

std::tuple<D,std::vector<IDs>> clean_polygons(VRef v,const IDs& offsets,const IDs& ids,bool same,int erase_mode)
{
    if (v.cols()!=3 || !v.allFinite() || v.rows()>index_max || erase_mode<0 || erase_mode>2 ||
        offsets.size()==0 || offsets(0)!=0 || offsets(offsets.size()-1)!=ids.size())
        throw std::invalid_argument("Invalid finite vertices, polygon offsets or duplicate policy");
    Points p;
    Triangles polygons;
    for (Eigen::Index i=0;i<v.rows();++i) p.emplace_back(v(i,0),v(i,1),v(i,2));
    for (Eigen::Index j=1;j<offsets.size();++j) {
        const int a=offsets(j-1),b=offsets(j);
        if (a<0 || b>ids.size() || b<a || b-a<3)
            throw std::invalid_argument("Each polygon requires at least three vertices");
        std::vector<std::size_t> face;
        for (int i=a;i<b;++i) {
            if (ids(i)<0 || ids(i)>=v.rows()) throw std::invalid_argument("Polygon vertex row is out of range");
            face.push_back(ids(i));
        }
        polygons.push_back(std::move(face));
    }
    using Policy=PMP::Duplicate_polygon_erase_policy;
    const auto policy=erase_mode==0 ? Policy::KEEP_ONE : erase_mode==1 ? Policy::ERASE_ALL : Policy::KEEP_ONE_IF_ODD;
    PMP::repair_polygon_soup(p,polygons,CGAL::parameters::require_same_orientation(same).erase_policy(policy));
    std::vector<IDs> output;
    for (const auto& face:polygons) {
        if (face.size()<3) throw std::runtime_error("CGAL returned a degenerate polygon row");
        IDs row(face.size());
        for (std::size_t i=0;i<face.size();++i) {
            if (face[i]>=p.size() || face[i]>std::size_t(index_max))
                throw std::runtime_error("CGAL returned an invalid polygon row");
            row(i)=static_cast<int>(face[i]);
        }
        output.push_back(std::move(row));
    }
    return {vertices(p),std::move(output)};
}

struct Sources : PMP::Default_orientation_visitor {
    std::vector<int>* from;
    explicit Sources(std::vector<int>& provenance):from(&provenance) {}
    void duplicated_vertex(std::size_t old,std::size_t new_row) {
        if (old>=from->size() || new_row!=from->size() || new_row>=std::size_t(index_max))
            throw std::runtime_error("CGAL generated invalid soup duplication provenance");
        const int row=from->at(old);
        from->push_back(row);
    }
};

std::tuple<D,I,IDs> orient_with_duplication(VRef v,FRef f)
{
    auto [p,rows]=sindre_repair::read_soup(v,f);
    check_triangle_geometry(p,rows,"Soup orientation does not accept degenerate faces");
    std::vector<int> provenance(v.rows());
    std::iota(provenance.begin(),provenance.end(),0);
    if (!rows.empty()) PMP::orient_polygon_soup(p,rows,CGAL::parameters::visitor(Sources(provenance)));
    if (p.size()!=provenance.size() || rows.size()!=std::size_t(f.rows()) ||
        !PMP::is_polygon_soup_a_polygon_mesh(rows))
        throw std::runtime_error("CGAL did not produce an orientable soup");
    I out=triangle_rows(rows,p.size());
    for (Eigen::Index i=0;i<f.rows();++i) {
        std::array<int,3> a{f(i,0),f(i,1),f(i,2)};
        std::array<int,3> b{provenance[out(i,0)],provenance[out(i,1)],provenance[out(i,2)]};
        std::sort(a.begin(),a.end());
        std::sort(b.begin(),b.end());
        if (a!=b) throw std::runtime_error("CGAL changed source triangle incidence");
    }
    return {vertices(p),std::move(out),Eigen::Map<const IDs>(provenance.data(),provenance.size())};
}

I orient_with_reference(VRef v,FRef f,VRef r,FRef rf,bool reference_is_mesh)
{
    auto [p,tri]=sindre_repair::read_soup(v,f);
    auto [ref,ref_tri]=sindre_repair::read_soup(r,rf);
    if (std::none_of(ref_tri.begin(),ref_tri.end(),[&](const auto& a) {
            return !CGAL::collinear(ref[a[0]],ref[a[1]],ref[a[2]]);
        }))
        throw std::invalid_argument("Reference requires a nondegenerate triangle");
    check_triangle_geometry(p,tri,"Cannot orient degenerate target triangles");
    if (reference_is_mesh) {
        const auto mesh=surface(r,rf,true);
        require_manifold(mesh);
        PMP::orient_triangle_soup_with_reference_triangle_mesh(mesh,p,tri);
    } else {
        PMP::orient_triangle_soup_with_reference_triangle_soup(ref,ref_tri,p,tri);
    }
    return triangle_rows(tri,p.size());
}
}

void bind_repair_soup_modes(nb::module_& m)
{
    m.def("clean_polygon_soup",&clean_polygons,nb::call_guard<nb::gil_scoped_release>());
    m.def("orient_soup_with_duplication",&orient_with_duplication,nb::call_guard<nb::gil_scoped_release>());
    m.def("orient_soup_with_reference",&orient_with_reference,nb::call_guard<nb::gil_scoped_release>());
}
