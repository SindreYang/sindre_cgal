// CGAL 二维组合映射的抽象多边形侧边粘接和曲面拓扑验算。
#include "compas.h"
#include <CGAL/Combinatorial_map.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {
struct Items {
    using Use_index=CGAL::Tag_true;
    using Index_type=std::uint32_t;
    template<class> struct Dart_wrapper {};
};
using Map=CGAL::Combinatorial_map<2,Items>;
using Dart=Map::Dart_descriptor;
using Matrix=compas::RowMatrixXi;
using IndexRows=Eigen::Ref<const Matrix>;
using Counts=Eigen::Ref<const Eigen::VectorXi>;

template<unsigned dimension>
int orbits(const Map& cmap,const std::vector<Dart>& darts,const std::vector<int>& original,
           std::vector<int>& ids)
{
    ids.assign(darts.size(),-1);
    int result=0;
    for (std::size_t i=0;i<darts.size();++i) {
        if (ids[i]>=0) continue;
        auto orbit=cmap.darts_of_cell<dimension>(darts[i]);
        for (auto it=orbit.begin();it!=orbit.end();++it) {
            const int original_id=original.at(static_cast<Dart>(it));
            if (original_id<0 || (ids[original_id]>=0 && ids[original_id]!=result))
                throw std::runtime_error("CGAL returned inconsistent dart orbits");
            ids[original_id]=result;
        }
        ++result;
    }
    return result;
}

Eigen::VectorXi vector(const std::vector<int>& ids)
{
    Eigen::VectorXi out(ids.size());
    std::copy(ids.begin(),ids.end(),out.data());
    return out;
}

auto analyze(Counts counts,IndexRows pairs)
{
    if (pairs.cols()!=2) throw std::invalid_argument("Expected paired sides with shape (N, 2)");
    std::int64_t total=0;
    constexpr int cap=5000000;
    for (Eigen::Index f=0;f<counts.size();++f) {
        if (counts[f]<3) throw std::invalid_argument("A chart polygon requires at least three sides");
        total+=counts[f];
        if (total>cap) throw std::invalid_argument("Number of input polygon sides exceeds 5 million");
    }
    if (pairs.rows()>total/2)
        throw std::invalid_argument("Too many side pairings: each side can be paired at most once");
    const int n=static_cast<int>(total);
    std::vector<int> partner(n,-1);
    for (Eigen::Index i=0;i<pairs.rows();++i) {
        const int a=pairs(i,0),b=pairs(i,1);
        if (a<0 || a>=n || b<0 || b>=n || a==b || partner[a]>=0 || partner[b]>=0)
            throw std::invalid_argument("Invalid pairing: distinct in-range sides may each be used only once");
        partner[a]=b;
        partner[b]=a;
    }

    Map map;
    std::vector<Dart> darts;
    darts.reserve(n);
    std::vector<int> original_face;
    original_face.reserve(n);
    for (Eigen::Index f=0;f<counts.size();++f) {
        const Dart first=map.make_combinatorial_polygon(counts[f]);
        Dart current=first;
        for (int i=0;i<counts[f];++i) {
            darts.push_back(current);
            original_face.push_back(static_cast<int>(f));
            current=map.beta<1>(current);
        }
        if (current!=first) throw std::runtime_error("Invalid CGAL polygon cycle");
    }
    std::vector<int> original(map.upper_bound_on_dart_ids(),-1);
    for (int i=0;i<n;++i) original.at(darts[i])=i;
    for (Eigen::Index i=0;i<pairs.rows();++i) {
        const Dart a=darts[pairs(i,0)],b=darts[pairs(i,1)];
        if (!map.is_sewable<2>(a,b))
            throw std::invalid_argument("This pair of sides is not sewable in the orientable CGAL map");
        map.sew<2>(a,b);
    }
    if (!map.is_valid(false)) throw std::runtime_error("CGAL rejected the glued combinatorial map");

    std::vector<int> vertex,edge,face,component;
    const int nv=orbits<0>(map,darts,original,vertex);
    const int ne=orbits<1>(map,darts,original,edge);
    const int nf=orbits<2>(map,darts,original,face);
    const int nc=orbits<3>(map,darts,original,component);
    if (nf!=counts.size() || face!=original_face)
        throw std::runtime_error("CGAL face orbits do not match the supplied chart polygons");

    std::vector<int> next(n),prev(n),twin(n);
    Matrix sides(n,7);
    for (int i=0;i<n;++i) {
        next[i]=original.at(map.beta<1>(darts[i]));
        prev[i]=original.at(map.beta<0>(darts[i]));
        twin[i]=map.is_free<2>(darts[i]) ? -1 : original.at(map.beta<2>(darts[i]));
        if (twin[i]!=partner[i])
            throw std::runtime_error("CGAL side involution differs from the input pairings");
        sides.row(i)<<vertex[i],vertex[next[i]],edge[i],face[i],component[i],twin[i],next[i];
    }

    std::vector<int> vertex_component(nv,-1),edge_component(ne,-1),face_component(nf,-1);
    std::vector<int> link_right(n,-1),link_left(n,-1);
    std::vector<int> link_endpoints(nv,0),link_counts(nv,0);
    std::vector<int> any(nv,-1),open_link_start(nv,-1);
    std::vector<int> boundary_out(nv,-1),boundary_in(nv,-1);
    auto assign=[&](std::vector<int>& a,int i,int c) {
        if (a[i]>=0 && a[i]!=c) throw std::runtime_error("A CGAL cell spans multiple components");
        a[i]=c;
    };
    for (int i=0;i<n;++i) {
        const int v=vertex[i], w=vertex[next[i]], c=component[i];
        assign(vertex_component,v,c);assign(edge_component,edge[i],c);assign(face_component,face[i],c);
        any[v]=i;
        ++link_counts[v];
        if (twin[i]>=0) {
            const int j=twin[i];
            if (vertex[j]!=w || vertex[next[j]]!=v || edge[i]!=edge[j] || component[i]!=component[j])
                throw std::runtime_error("CGAL did not glue opposite endpoint orientations consistently");
            link_right[i]=next[j];
        } else {
            if (boundary_out[v]>=0 || boundary_in[w]>=0)
                throw std::invalid_argument("Gluing has a nonmanifold boundary vertex");
            boundary_out[v]=i;
            boundary_in[w]=i;
            ++link_endpoints[v];
        }
        if (twin[prev[i]]>=0) link_left[i]=twin[prev[i]];
        else {
            open_link_start[v]=i;
            ++link_endpoints[v];
        }
    }

    // 每个顶点的面角链必须构成单个圆或区间；不以 Euler 相符代替流形判定。
    for (int i=0;i<n;++i) {
        const int l=link_left[i],r=link_right[i];
        if ((l>=0 && (link_right[l]!=i || vertex[l]!=vertex[i]))
            || (r>=0 && (link_left[r]!=i || vertex[r]!=vertex[i])))
            throw std::invalid_argument("Gluing creates an inconsistent corner link");
    }
    for (int v=0;v<nv;++v) {
        const bool open=link_endpoints[v]!=0;
        if (open && (link_endpoints[v]!=2 || boundary_in[v]<0 || boundary_out[v]<0))
            throw std::invalid_argument("Gluing creates a branched or partial vertex link");
        const int start=open ? open_link_start[v] : any[v];
        int current=start;
        for (int count=0;count<link_counts[v];++count) {
            if (current<0 || (count && current==start) || vertex[current]!=v)
                throw std::invalid_argument("Gluing creates multiple fan components at a vertex");
            current=link_right[current];
        }
        if (current!=(open ? -1 : start))
            throw std::invalid_argument("Gluing creates an invalid vertex link");
    }

    Matrix summary=Matrix::Zero(nc,6);
    for (int c:vertex_component) ++summary(c,0);
    for (int c:edge_component) ++summary(c,1);
    for (int c:face_component) ++summary(c,2);
    std::vector<int> offsets{0},boundary,owners;
    std::vector<bool> seen(n,false);
    for (int i=0;i<n;++i) {
        if (twin[i]>=0 || seen[i]) continue;
        const int c=component[i];
        int j=i;
        do {
            if (j<0 || seen[j] || twin[j]>=0 || component[j]!=c)
                throw std::runtime_error("Gluing boundary does not close as a simple dart cycle");
            seen[j]=true;
            boundary.push_back(j);
            j=boundary_out[vertex[next[j]]];
        } while (j!=i);
        offsets.push_back(static_cast<int>(boundary.size()));
        owners.push_back(c);
        ++summary(c,3);
    }
    for (int c=0;c<nc;++c) {
        int chi=summary(c,0)-summary(c,1)+summary(c,2);
        const int g2=2-summary(c,3)-chi;
        if (g2<0 || g2%2)
            throw std::invalid_argument("Gluing is not a valid oriented compact 2-manifold");
        summary(c,4)=chi;
        summary(c,5)=g2/2;
    }
    return std::make_tuple(std::move(sides),std::move(summary),vector(offsets),vector(boundary),vector(owners));
}
}

NB_MODULE(_polygon_gluings,m)
{
    m.def("analyze",&analyze,"side_counts"_a,"pairings"_a,
          nb::call_guard<nb::gil_scoped_release>());
}
