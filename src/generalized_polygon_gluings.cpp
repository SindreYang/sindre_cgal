// CGAL 二维广义映射：有向与扭转粘接、局部链接和曲面分类。
#include "compas.h"
#include <CGAL/Generalized_map.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {
struct Items {
    using Use_index=CGAL::Tag_true;
    using Index_type=std::uint32_t;
    template<class> struct Dart_wrapper {};
};
using Map=CGAL::Generalized_map<2,Items>;
using Dart=Map::Dart_descriptor;
using Matrix=compas::RowMatrixXi;
using Rows=Eigen::Ref<const Matrix>;
using Vector=Eigen::Ref<const Eigen::VectorXi>;

template<unsigned dimension>
int collect(const Map& m,const std::vector<Dart>& darts,const std::vector<int>& input,
            std::vector<int>& id,std::vector<Dart>* reps=nullptr)
{
    id.assign(darts.size(),-1);
    int count=0;
    for (std::size_t i=0;i<darts.size();++i) {
        if (id[i]>=0) continue;
        if (reps) reps->push_back(darts[i]);
        auto orbit=m.darts_of_cell<dimension>(darts[i]);
        for (auto it=orbit.begin();it!=orbit.end();++it) {
            const int source=input.at(static_cast<Dart>(it));
            if (source<0 || (id[source]>=0 && id[source]!=count))
                throw std::runtime_error("CGAL generalized map orbits are inconsistent");
            id[source]=count;
        }
        ++count;
    }
    return count;
}

Eigen::VectorXi output(const std::vector<int>& data)
{
    Eigen::VectorXi v(data.size());
    std::copy(data.begin(),data.end(),v.data());
    return v;
}

auto analyze(Vector counts,Rows pairs,Vector same)
{
    if (pairs.cols()!=2 || same.size()!=pairs.rows() ||
        (same.array()<0).any() || (same.array()>1).any())
        throw std::invalid_argument("Expected distinct side pairings with one direction flag each");
    constexpr int side_cap=2500000;
    std::int64_t n64=0;
    for (Eigen::Index i=0;i<counts.size();++i) {
        if (counts[i]<3) throw std::invalid_argument("A chart polygon needs at least three sides");
        n64+=counts[i];
        if (n64>side_cap) throw std::invalid_argument("More than 2.5 million input sides");
    }
    const int n=static_cast<int>(n64);
    if (pairs.rows()>n/2) throw std::invalid_argument("Each side may be paired only once");
    std::vector<int> partner(n,-1), twist(n,-1);
    for (Eigen::Index i=0;i<pairs.rows();++i) {
        const int a=pairs(i,0),b=pairs(i,1);
        if (a<0 || a>=n || b<0 || b>=n || a==b || partner[a]>=0 || partner[b]>=0)
            throw std::invalid_argument("Invalid pairing: distinct in-range sides may each be used only once");
        partner[a]=b; partner[b]=a;
        twist[a]=twist[b]=same[i];
    }

    Map m;
    std::vector<Dart> darts;
    std::vector<int> chart,first;
    darts.reserve(2*n);
    chart.reserve(n);
    first.reserve(counts.size()+1);
    first.push_back(0);
    for (Eigen::Index f=0;f<counts.size();++f) {
        const Dart begin=m.make_combinatorial_polygon(counts[f]);
        Dart d=begin;
        for (int i=0;i<counts[f];++i) {
            darts.push_back(d);
            darts.push_back(m.alpha<0>(d));
            chart.push_back(static_cast<int>(f));
            d=m.next(d);
        }
        if (d!=begin) throw std::runtime_error("CGAL generalized map has an invalid polygon cycle");
        first.push_back(static_cast<int>(chart.size()));
    }
    std::vector<int> by_dart(m.upper_bound_on_dart_ids(),-1);
    for (int i=0;i<2*n;++i) by_dart.at(darts[i])=i;

    for (Eigen::Index i=0;i<pairs.rows();++i) {
        const Dart a=darts[2*pairs(i,0)];
        // alpha2 把相同端点连接起来。同向配原半边起点，反向配对端。
        const Dart b=darts[2*pairs(i,1)+(same[i] ? 0 : 1)];
        if (!m.is_sewable<2>(a,b)) throw std::invalid_argument("CGAL rejected this side pairing");
        m.sew<2>(a,b);
    }
    if (!m.is_valid(false)) throw std::runtime_error("CGAL rejected the sewn generalized map");

    std::vector<int> V,E,F,C;
    std::vector<Dart> representative;
    const int nv=collect<0>(m,darts,by_dart,V);
    const int ne=collect<1>(m,darts,by_dart,E);
    const int nf=collect<2>(m,darts,by_dart,F);
    const int nc=collect<3>(m,darts,by_dart,C,&representative);
    if (nf!=counts.size()) throw std::runtime_error("Sewing unexpectedly changed the chart faces");

    std::vector<int> visit1(2*n),visit2(2*n),count_v(nv,0);
    std::vector<std::array<int,2>> open_flags(nv,{-1,-1});
    std::vector<int> vertex_comp(nv,-1),edge_comp(ne,-1),face_comp(nf,-1);
    auto assign=[](std::vector<int>& group,int id,int c){
        if (group[id]>=0 && group[id]!=c) throw std::runtime_error("A native cell spans distinct components");
        group[id]=c;
    };
    Matrix sides(n,8);
    for (int i=0;i<2*n;++i) {
        const int edge=i/2,opp=i^1,flag=i%2;
        const Dart d=darts[i];
        const auto alpha2=m.is_free<2>(d) ? -1 : by_dart.at(m.alpha<2>(d));
        const int wanted=partner[edge]<0 ? -1 : 2*partner[edge]+(flag^(twist[edge]==0));
        if (alpha2!=wanted || by_dart.at(m.alpha<0>(d))!=opp
            || E[i]!=E[opp] || F[i]!=chart[edge] || C[i]!=C[opp])
            throw std::runtime_error("The native generalized map changed the expected endpoint identifications");
        visit1[i]=by_dart.at(m.alpha<1>(d));
        visit2[i]=alpha2;
        ++count_v[V[i]];
        assign(vertex_comp,V[i],C[i]);assign(edge_comp,E[i],C[i]);assign(face_comp,F[i],C[i]);
        if (alpha2<0) {
            auto& v=open_flags[V[i]];
            if (v[0]<0) v[0]=i;
            else if (v[1]<0) v[1]=i;
            else throw std::invalid_argument("Gluing has a nonmanifold boundary vertex");
        }
        if (!flag)
            sides.row(edge)<<V[i],V[opp],E[i],F[i],C[i],partner[edge],
                             by_dart.at(m.next(d))/2,twist[edge];
    }

    // 顶点链接由 alpha1 跨面角、alpha2 跨粘合边；必须是一个连通圆/区间。
    for (int i=0;i<2*n;++i) {
        const int a=visit1[i],b=visit2[i];
        if (a<0 || a==i || visit1[a]!=i || V[a]!=V[i] ||
            (b>=0 && (b==i || visit2[b]!=i || V[b]!=V[i])))
            throw std::invalid_argument("Invalid corner link involution in the quotient");
    }
    std::vector<bool> visited(2*n,false);
    std::vector<int> trail;
    for (int i=0;i<2*n;++i) {
        if (visited[i]) continue;
        trail.clear();trail.push_back(i);visited[i]=true;
        int open=0;
        for (std::size_t j=0;j<trail.size();++j) {
            const int x=trail[j];
            for (const int q:{visit1[x],visit2[x]}) {
                if (q<0) {++open;continue;}
                if (!visited[q]) {visited[q]=true;trail.push_back(q);}
            }
        }
        if (trail.size()!=static_cast<std::size_t>(count_v[V[i]]) || (open!=0 && open!=2))
            throw std::invalid_argument("Vertex link is disconnected or not a circle/interval");
    }

    Matrix components=Matrix::Zero(nc,8);
    for (int i:vertex_comp) ++components(i,0);
    for (int i:edge_comp) ++components(i,1);
    for (int i:face_comp) ++components(i,2);
    std::vector<bool> boundary_seen(n,false);
    std::vector<int> offsets{0},owners;
    std::vector<std::array<int,2>> steps;
    for (int i=0;i<n;++i) {
        if (partner[i]>=0 || boundary_seen[i]) continue;
        const int c=C[2*i],start=2*i;
        int flag=start;
        do {
            const int side=flag/2;
            if (flag<0 || boundary_seen[side] || partner[side]>=0 || C[flag]!=c)
                throw std::runtime_error("Invalid boundary cycle in the sewn generalized map");
            boundary_seen[side]=true;
            steps.push_back({side,flag%2 ? -1 : 1});
            const int terminal=flag^1;
            const auto& boundary=open_flags[V[terminal]];
            if (boundary[0]!=terminal && boundary[1]!=terminal)
                throw std::runtime_error("Boundary endpoint does not occur in its vertex link");
            flag=boundary[0]==terminal ? boundary[1] : boundary[0];
        } while (flag!=start);
        offsets.push_back(static_cast<int>(steps.size())); owners.push_back(c);
        ++components(c,3);
    }

    // 面的符号在反向粘接处相同、在同向粘接处相反。独立核对 CGAL 可定向性。
    std::vector<int> sign(nf,-1);
    std::vector<bool> orientable(nc,true);
    for (int i=0;i<nf;++i) {
        if (sign[i]>=0) continue;
        trail.clear();trail.push_back(i);sign[i]=0;
        for (std::size_t k=0;k<trail.size();++k) {
            const int f=trail[k];
            for (int e=first[f];e<first[f+1];++e) {
                if (partner[e]<0) continue;
                const int other=chart[partner[e]],want=sign[f]^twist[e];
                if (sign[other]<0) {sign[other]=want;trail.push_back(other);}
                else if (sign[other]!=want) orientable[face_comp[f]]=false;
            }
        }
    }
    std::vector<bool> native_oriented(nc,true);
    if (nc>0) {
        // 与 CGAL 的全图测试一样显式分配两个 mark；6.2.1 的逐分量默认
        // 清理会在含自由 dart 的分量原地循环，因此这里按已知 dart 范围清理。
        const auto ccmark=m.get_new_mark(), omark=m.get_new_mark();
        for (int c=0;c<nc;++c)
            native_oriented[c]=m.is_cc_orientable(representative[c],ccmark,omark);
        for (const auto dart:darts) {
            if (m.is_marked(dart,ccmark)) m.unmark(dart,ccmark);
            if (m.is_marked(dart,omark)) m.unmark(dart,omark);
        }
        m.free_mark(ccmark);m.free_mark(omark);
    }
    for (int c=0;c<nc;++c) {
        const bool oriented=native_oriented[c];
        if (oriented!=orientable[c])
            throw std::runtime_error("CGAL and the independent chart-orientation check disagree");
        const int chi=components(c,0)-components(c,1)+components(c,2);
        const int q=2-components(c,3)-chi;
        if (q<0 || (oriented && q%2) || (!oriented && q==0))
            throw std::invalid_argument("The quotient is not a compact connected 2-manifold");
        components(c,4)=chi;
        components(c,5)=oriented ? 1 : 0;
        components(c,6)=oriented ? q/2 : -1;
        components(c,7)=oriented ? 0 : q;
    }
    Matrix b(steps.size(),2);
    for (std::size_t i=0;i<steps.size();++i) b.row(i)<<steps[i][0],steps[i][1];
    return std::make_tuple(std::move(sides),std::move(components),output(offsets),
                           std::move(b),output(owners));
}
}

NB_MODULE(_generalized_polygon_gluings,m)
{
    m.def("analyze",&analyze,"side_counts"_a,"pairings"_a,"same_direction"_a,
          nb::call_guard<nb::gil_scoped_release>());
}
