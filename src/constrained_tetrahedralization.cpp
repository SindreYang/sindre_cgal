// 对闭合多面体施加逐三角面约束的 CGAL 共形约束 Delaunay 剖分。
#include "volume_meshing_input.h"
#include <CGAL/make_conforming_constrained_Delaunay_triangulation_3.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <set>
#include <tuple>
#include <vector>

namespace {
using K = compas::Kernel;
using P = K::Point_3;

auto tetrahedralize(mesh_query::VRef V, mesh_query::FRef F)
{
    const auto limit=(std::numeric_limits<int>::max)();
    if (F.rows() > limit/3)
        throw std::invalid_argument("Too many input faces for the triangulation index contract");
    auto mesh = volume_meshing::checked_boundary(V,F);
    std::map<std::tuple<double,double,double>,int> original_ids;
    for (int i=0;i<V.rows();++i) {
        if (!original_ids.emplace(std::tuple{V(i,0),V(i,1),V(i,2)},i).second)
            throw std::invalid_argument("Coincident source vertices in a constrained shell");
    }
    const double safe_coordinate = std::sqrt((std::numeric_limits<double>::max)())/128.;
    if (V.cwiseAbs().maxCoeff() > safe_coordinate)
        throw std::invalid_argument("PLC coordinates exceed the safe floating point range");
    const auto src = [&](int f,int k) { return P(V(F(f,k),0),V(F(f,k),1),V(F(f,k),2)); };
    const P a=src(0,0), b=src(0,1), c=src(0,2);
    if (std::all_of(mesh.points().begin(),mesh.points().end(),[&](const P& p) {
        return CGAL::coplanar(a,b,c,p);
    }))
        throw std::invalid_argument("PLC vertices must span three dimensions");

    // 默认每个输入面为一个 PLC 面；Surface_mesh 保留原面构造顺序。
    const auto ccdt = CGAL::make_conforming_constrained_Delaunay_triangulation_3(mesh);
    const auto& tr=ccdt.triangulation();
    using Tr=std::remove_cvref_t<decltype(tr)>;
    using Cell=Tr::Cell_handle;
    using Vertex=Tr::Vertex_handle;
    using Facet=Tr::Facet;
    const auto nv=tr.number_of_vertices(), nt=tr.number_of_finite_cells(), nf=ccdt.number_of_constrained_facets();
    if (tr.dimension()!=3 || nt==0 || nf==0)
        throw std::runtime_error("CGAL constrained 3D triangulation returned an empty complex");
    if ((std::max)({nv,nt,nf}) > static_cast<std::size_t>(limit))
        throw std::overflow_error("Constrained triangulation output exceeds int32 capacity");

    compas::RowMatrixXd vertices(nv,3);
    Eigen::VectorXi source_vertices(nv);
    source_vertices.setConstant(-1);
    std::vector<bool> pres(V.rows(),false);
    std::map<Vertex,int> ids;
    int i=0;
    for (Vertex v : tr.finite_vertex_handles()) {
        const P p=v->point();
        if (!std::isfinite(p.x()) || !std::isfinite(p.y()) || !std::isfinite(p.z()))
            throw std::runtime_error("CGAL returned nonfinite PLC vertices");
        vertices.row(i) << p.x(),p.y(),p.z();
        ids.emplace(v,i);
        if (const auto s=original_ids.find({p.x(),p.y(),p.z()}); s!=original_ids.end()) {
            source_vertices(i) = s->second;
            pres[s->second]=true;
        }
        ++i;
    }
    if (std::find(pres.begin(),pres.end(),false)!=pres.end())
        throw std::runtime_error("CGAL lost a source PLC vertex");

    // 从无穷单元沿未受约束面泛洪：凹壳凸包内的外部单元也应标为外部。
    std::set<Cell> outside{tr.infinite_cell()};
    std::vector<Cell> queue{tr.infinite_cell()};
    const auto constrained = [&](Cell ch,int face) {
        return ccdt.is_facet_constrained(ch,face) || ccdt.is_facet_constrained(tr.mirror_facet(Facet{ch,face}));
    };
    for (std::size_t q=0;q<queue.size();++q) {
        const Cell ch=queue[q];
        for (int j=0;j<4;++j) {
            const Cell next=ch->neighbor(j);
            if (!constrained(ch,j) && outside.insert(next).second) queue.push_back(next);
        }
    }

    compas::RowMatrixXi cells(nt,4);
    Eigen::VectorXi interior(nt);
    int inside_count=0;
    std::size_t required_boundary_count=0;
    i=0;
    for (Cell ch : tr.finite_cell_handles()) {
        const auto side=CGAL::orientation(ch->vertex(0)->point(),ch->vertex(1)->point(),
                                          ch->vertex(2)->point(),ch->vertex(3)->point());
        if (side==CGAL::COPLANAR)
            throw std::runtime_error("CGAL returned a degenerate PLC tetrahedron");
        for (int j=0;j<4;++j) cells(i,j)=ids.at(ch->vertex(j));
        if (side==CGAL::NEGATIVE) std::swap(cells(i,0),cells(i,1));
        interior(i)=outside.contains(ch)?0:1;
        inside_count+=interior(i);
        if (interior(i)) {
            for (int j=0;j<4;++j) {
                if (outside.contains(ch->neighbor(j))) {
                    ++required_boundary_count;
                    if (!constrained(ch,j))
                        throw std::runtime_error("An interior PLC boundary face lost its constraint");
                }
            }
        }
        ++i;
    }
    if (inside_count==0 || required_boundary_count!=nf)
        throw std::runtime_error("CGAL constrained facets do not enclose the expected volume");

    compas::RowMatrixXi facets(nf,3);
    Eigen::VectorXi source_faces(nf);
    std::vector<bool> found(F.rows(),false);
    i=0;
    for (Facet ft : ccdt.constrained_facets()) {
        const auto other=tr.mirror_facet(ft);
        const bool out0=outside.contains(ft.first), out1=outside.contains(other.first);
        if (out0==out1)
            throw std::runtime_error("CGAL constraint does not separate interior and exterior");
        const auto source=ccdt.is_facet_constrained(ft)?ccdt.face_constraint_index(ft):ccdt.face_constraint_index(other);
        if (source<0 || source>=F.rows())
            throw std::runtime_error("CGAL returned an invalid PLC source face");
        const auto inside=out0?other:ft;
        std::array<Vertex,3> corners;
        for (int j=0,k=0;j<4;++j) if (j!=inside.second) corners[k++]=inside.first->vertex(j);
        const auto& witness=inside.first->vertex(inside.second)->point();
        const auto side=CGAL::orientation(corners[0]->point(),corners[1]->point(),corners[2]->point(),witness);
        if (side==CGAL::COPLANAR)
            throw std::runtime_error("CGAL returned a degenerate PLC boundary face");
        if (side==CGAL::POSITIVE) std::swap(corners[0],corners[1]);
        facets.row(i) << ids.at(corners[0]),ids.at(corners[1]),ids.at(corners[2]);
        source_faces(i)=static_cast<int>(source);
        found[source]=true;
        ++i;
    }
    if (static_cast<std::size_t>(i)!=nf || std::find(found.begin(),found.end(),false)!=found.end())
        throw std::runtime_error("At least one source PLC triangle has no recovered constraint");
    return std::make_tuple(std::move(vertices),std::move(cells),std::move(interior),
                           std::move(facets),std::move(source_faces),std::move(source_vertices));
}
}

NB_MODULE(_constrained_tetrahedralization,m) { m.def("tetrahedralize",&tetrahedralize); }
