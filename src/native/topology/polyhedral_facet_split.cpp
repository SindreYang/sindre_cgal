// 原生 Polyhedron_3 按指定对角线拆分单个平面凸面。
#include "compas.h"
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Polygon_2.h>
#include <CGAL/Polygon_mesh_processing/polygon_soup_to_polygon_mesh.h>
#include <CGAL/Polyhedron_3.h>
#include <CGAL/Polyhedron_incremental_builder_3.h>
#include <CGAL/Polyhedron_items_with_id_3.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {
using K=CGAL::Exact_predicates_exact_constructions_kernel;
using Poly=CGAL::Polyhedron_3<K,CGAL::Polyhedron_items_with_id_3>;
using Rows=Eigen::Ref<const compas::RowMatrixXd>;
using Ids=Eigen::Ref<const Eigen::VectorXi>;
using Loop=std::vector<int>;
using Loops=std::vector<Loop>;

K::Point_3 point(Rows v,int idx) { return K::Point_3(v(idx,0),v(idx,1),v(idx,2)); }

struct Builder : CGAL::Modifier_base<Poly::HalfedgeDS> {
    Rows coords;
    const Loops& faces;
    int total;
    Builder(Rows xyz,const Loops& loops,int corners):coords(xyz),faces(loops),total(corners) {}
    void operator()(Poly::HalfedgeDS& hds) override {
        CGAL::Polyhedron_incremental_builder_3<Poly::HalfedgeDS> b(hds,false);
        b.begin_surface(coords.rows(),faces.size(),2*static_cast<std::size_t>(total));
        for(Eigen::Index i=0;i<coords.rows();++i)
            b.add_vertex(point(coords,static_cast<int>(i)))->id()=i;
        for (std::size_t i=0;i<faces.size();++i) {
            b.begin_facet()->id()=i;
            for(int index:faces[i]) b.add_vertex_to_facet(index);
            b.end_facet();
            if (b.error()) throw std::invalid_argument("CGAL rejected the polyhedral topology");
        }
        b.end_surface();
        if (b.error()) throw std::invalid_argument("CGAL rejected the polyhedral surface");
    }
};

void check_facet(Rows v,const Loop& row)
{
    const auto a=point(v,row[0]),b=point(v,row[1]),c=point(v,row[2]);
    const auto unit=CGAL::cross_product(b-a,c-a);
    if (unit.squared_length()==0) throw std::invalid_argument("The selected face must be strictly convex");
    auto projection=0;
    if (CGAL::abs(unit[1])>CGAL::abs(unit[projection])) projection=1;
    if (CGAL::abs(unit[2])>CGAL::abs(unit[projection])) projection=2;
    CGAL::Polygon_2<K> p;
    for (int i:row) {
        const auto q=point(v,i);
        if (!CGAL::coplanar(a,b,c,q)) throw std::invalid_argument("The selected face is not planar");
        p.push_back(K::Point_2(q[(projection+1)%3],q[(projection+2)%3]));
    }
    if (!p.is_simple() || !p.is_convex() || p.orientation()==CGAL::COLLINEAR)
        throw std::invalid_argument("The selected face must be a simple strictly convex polygon");
    for(std::size_t i=0;i<row.size();++i)
        if(CGAL::collinear(p[i],p[(i+1)%row.size()],p[(i+2)%row.size()]))
            throw std::invalid_argument("The selected face has a collinear corner");
}

Loop ordered(Poly::Facet_handle f)
{
    Loop out;
    auto start=f->facet_begin(),cur=start;
    do { out.push_back(static_cast<int>(cur->vertex()->id())); } while(++cur!=start);
    const auto first=std::min_element(out.begin(),out.end());
    std::rotate(out.begin(),first,out.end());
    return out;
}

auto split(Rows v,Ids offsets,Ids corners,int target,int a,int b)
{
    constexpr int limit=(std::numeric_limits<int>::max)();
    if (v.cols()!=3 || v.rows()<4 || v.rows()>limit || !v.allFinite() ||
        corners.size()>=limit-2 || offsets.size()<2 || offsets.size()>=limit-1 ||
        offsets(0)!=0 || offsets(offsets.size()-1)!=corners.size() ||
        target<0 || target>=offsets.size()-1 || a==b || a<0 || b<0 || a>=v.rows() || b>=v.rows())
        throw std::invalid_argument("Invalid polyhedral geometry, offsets or diagonal indices");
    Loops loops(offsets.size()-1);
    for(Eigen::Index i=0;i+1<offsets.size();++i) {
        const int lo=offsets(i),hi=offsets(i+1);
        if(lo<0 || hi<lo || hi>corners.size() || hi-lo<3)
            throw std::invalid_argument("Faces must have at least three corners");
        std::set<int> unique;
        for (int j=lo;j<hi;++j) {
            const int k=corners(j);
            if(k<0 || k>=v.rows() || !unique.insert(k).second)
                throw std::invalid_argument("Invalid or repeated face vertex");
            loops[i].push_back(k);
        }
    }
    const auto& row=loops[target];
    const auto first=std::find(row.begin(),row.end(),a),second=std::find(row.begin(),row.end(),b);
    if(first==row.end() || second==row.end() || row.size()<4)
        throw std::invalid_argument("Diagonal endpoints must belong to the selected face");
    const auto gap=(std::max)(first-second,second-first);
    if(gap==1 || gap==static_cast<std::ptrdiff_t>(row.size()-1))
        throw std::invalid_argument("Adjacent vertices are an edge, not a face diagonal");
    check_facet(v,row);
    if (!CGAL::Polygon_mesh_processing::is_polygon_soup_a_polygon_mesh(loops))
        throw std::invalid_argument("Polyhedral surface winding must be consistent and manifold");
    Poly p;
    Builder build(v,loops,static_cast<int>(corners.size()));
    p.delegate(build);
    auto f=p.facets_begin();
    for(;f!=p.facets_end() && f->id()!=std::size_t(target);++f) {}
    if(f==p.facets_end() || !p.is_valid())
        throw std::invalid_argument("Failed to build a valid CGAL polyhedron");
    Poly::Halfedge_handle pa,pb;
    auto h=f->facet_begin(),initial=h;
    do {
        const auto id=h->vertex()->id();
        if (id==std::size_t(a)) pa=h;
        if (id==std::size_t(b)) pb=h;
    } while(++h!=initial);
    // 新面不得在其他面已有同一对角线时制造重复边。
    for(auto cursor=p.edges_begin();cursor!=p.edges_end();++cursor) {
        const auto i=cursor->vertex()->id(), j=cursor->opposite()->vertex()->id();
        if ((i==std::size_t(a) && j==std::size_t(b)) || (i==std::size_t(b) && j==std::size_t(a)))
            throw std::invalid_argument("The proposed diagonal already exists elsewhere");
    }
    const auto cut=p.split_facet(pa,pb);
    if (!p.is_valid() || cut->is_border() || cut->opposite()->is_border() ||
        p.size_of_vertices()!=static_cast<std::size_t>(v.rows()) || p.size_of_facets()!=loops.size()+1)
        throw std::runtime_error("CGAL split did not produce two valid incident facets");
    const auto new_face=cut->facet()==f ? cut->opposite()->facet() : cut->facet();
    if (new_face==f) throw std::runtime_error("CGAL did not create a distinct face");
    Loop left=ordered(f),right=ordered(new_face);
    const auto find_edge=[](const Loop& r,int x,int y) {
        for(std::size_t i=0;i<r.size();++i)
            if(r[i]==x && r[(i+1)%r.size()]==y) return true;
        return false;
    };
    if (!((find_edge(left,a,b)&&find_edge(right,b,a)) || (find_edge(left,b,a)&&find_edge(right,a,b)))
        || left.size()+right.size()!=row.size()+2)
        throw std::runtime_error("CGAL diagonal did not split the original oriented loop");
    loops[target]=std::move(left);
    loops.push_back(std::move(right));
    Eigen::VectorXi out_offsets(loops.size()+1),ids(corners.size()+2),source(loops.size());
    Eigen::Index k=0;
    for(std::size_t i=0;i<loops.size();++i) {
        out_offsets(i)=static_cast<int>(k);
        source(i)=i+1==loops.size() ? target : static_cast<int>(i);
        for(int j:loops[i]) ids(k++)=j;
    }
    out_offsets(loops.size())=static_cast<int>(k);
    return std::make_tuple(std::move(out_offsets),std::move(ids),std::move(source));
}
}

NB_MODULE(_polyhedral_facet_split,m) { m.def("split",&split,nb::call_guard<nb::gil_scoped_release>()); }
