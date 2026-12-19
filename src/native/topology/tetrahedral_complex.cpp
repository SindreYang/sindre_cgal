// CGAL 三维剖分数据结构：已有四面体的有向面和边星。
#include "compas.h"
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Triangulation_data_structure_3.h>
#include <algorithm>
#include <array>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {
using Matrix=compas::RowMatrixXi;
using Vertices=compas::RowMatrixXd;
using Vector=Eigen::VectorXi;
using Kernel=CGAL::Exact_predicates_exact_constructions_kernel;
using TDS=CGAL::Triangulation_data_structure_3<>;
using Cell=TDS::Cell_handle;
using Edge=std::array<int,2>;
using Face=std::array<int,3>;
using Tet=std::array<int,4>;
constexpr int capacity=(std::numeric_limits<int>::max)();
struct Local {int row, slot;};
struct Facet {Face oriented; Local first, second{-1,-1};};
struct EdgeStar {Local seed; int second, count=0;};
using Result=std::tuple<Matrix,Matrix,Matrix,Matrix,Matrix,Vector,Vector>;

Face face(const Tet& t,int slot)
{
    Face out{};
    int j=0;
    for(int i=0;i<4;++i) if(i!=slot) out[j++]=t[i];
    if(slot%2) std::swap(out[0],out[1]);
    return out;
}

template<class A> A key(A a)
{
    std::sort(a.begin(),a.end());
    return a;
}

bool opposite(const Face& a,const Face& b)
{
    for(int i=0;i<3;++i)
        if(a[0]==b[i]) return a[1]==b[(i+2)%3] && a[2]==b[(i+1)%3];
    return false;
}

Result build(const Vertices& vertices,const Matrix& input)
{
    if(vertices.cols()!=3 || vertices.rows()>=capacity || !vertices.allFinite()
       || input.cols()!=4 || input.rows()>capacity/30)
        throw std::invalid_argument("Expected finite (N,3) coordinates and (M,4) cells within index capacity");
    if(!input.rows()) {
        Vector offsets(1); offsets[0]=0;
        return {Matrix(0,3),Matrix(0,2),Matrix(0,4),Matrix(0,4),Matrix(0,2),std::move(offsets),Vector(0)};
    }
    if(input.minCoeff()<0 || input.maxCoeff()>=vertices.rows())
        throw std::invalid_argument("Tetrahedron vertex index out of range");
    std::vector<Kernel::Point_3> points;
    points.reserve(vertices.rows());
    for(Eigen::Index v=0;v<vertices.rows();++v)
        points.emplace_back(vertices(v,0),vertices(v,1),vertices(v,2));

    const int n=static_cast<int>(input.rows()), ghost=static_cast<int>(vertices.rows());
    std::vector<Tet> cells;
    std::vector<Facet> facets;
    std::map<Face,int> ids;
    std::set<Tet> unique;
    Matrix cell_facets(n,4);
    for(int r=0;r<n;++r) {
        Tet t{input(r,0),input(r,1),input(r,2),input(r,3)};
        if(!unique.insert(key(t)).second) throw std::invalid_argument("Duplicate tetrahedron");
        const auto orientation=CGAL::orientation(points[t[0]],points[t[1]],points[t[2]],points[t[3]]);
        if(orientation==CGAL::COPLANAR) throw std::invalid_argument("Degenerate tetrahedron");
        // 保持输入面槽位，不强制输入单元采用同一种方向。
        cells.push_back(t);
        for(int s=0;s<4;++s) {
            auto f=face(t,s);
            if(orientation==CGAL::NEGATIVE) std::swap(f[0],f[1]);
            const auto [it,inserted]=ids.emplace(key(f),static_cast<int>(facets.size()));
            const int id=it->second;
            cell_facets(r,s)=id;
            if(inserted) facets.push_back({f,{r,s}});
            else {
                auto& prior=facets[id];
                if(prior.second.row!=-1) throw std::invalid_argument("Nonmanifold tetrahedral face");
                if(!opposite(prior.oriented,f)) throw std::invalid_argument("Adjacent tetrahedra lie on the same side of their shared face");
                prior.second={r,s};
            }
        }
        // TDS 单元统一正向；输出时将槽位映射回原始输入。
        if(orientation==CGAL::NEGATIVE) std::swap(cells.back()[0],cells.back()[1]);
    }
    auto native_slot=[&](const Local& l){
        return l.slot==0 && input(l.row,0)!=cells[l.row][0] ? 1
             : l.slot==1 && input(l.row,0)!=cells[l.row][0] ? 0 : l.slot;
    };

    TDS tds;
    tds.set_dimension(3);
    std::vector<TDS::Vertex_handle> handles(vertices.rows()+1);
    std::vector<Cell> refs;
    std::map<const TDS::Cell*,int> cell_ids;
    auto allocate=[&](const Tet& t,int row) {
        for(int v:t) if(handles[v]==TDS::Vertex_handle()) handles[v]=tds.create_vertex();
        auto c=tds.create_cell(handles[t[0]],handles[t[1]],handles[t[2]],handles[t[3]]);
        for(int v:t) handles[v]->set_cell(c);
        refs.push_back(c);
        cell_ids.emplace(std::addressof(*c),row);
    };
    for(int r=0;r<n;++r) allocate(cells[r],r);

    // 边界面用仅内部可见的锥单元封口，保证 CGAL 原生边环游走不经过空句柄。
    // 不改写或填充调用者的体网格；人工单元不会出现在输出中。
    std::map<Face,std::pair<Local,Face>> open_ghost;
    std::set<Face> sealed_ghost;
    for(const auto& f:facets) {
        const auto a=f.first,b=f.second;
        if(b.row>=0) {
            tds.set_adjacency(refs[a.row],native_slot(a),refs[b.row],native_slot(b));
            continue;
        }
        const auto z=f.oriented;
        const Tet t{z[0],z[1],z[2],ghost};
        const int r=static_cast<int>(cells.size());
        cells.push_back(t);
        allocate(t,r);
        tds.set_adjacency(refs[a.row],native_slot(a),refs[r],3);
        for(int s=0;s<3;++s) {
            const auto oriented=face(t,s), k=key(oriented);
            if(sealed_ghost.count(k)) throw std::invalid_argument("Nonmanifold tetrahedral boundary edge");
            const auto [it,inserted]=open_ghost.emplace(k,std::make_pair(Local{r,s},oriented));
            if(!inserted) {
                if(!opposite(it->second.second,oriented)) throw std::invalid_argument("Inconsistent tetrahedral boundary orientation");
                const auto p=it->second.first;
                tds.set_adjacency(refs[p.row],p.slot,refs[r],s);
                open_ghost.erase(it);
                sealed_ghost.insert(k);
            }
        }
    }
    if(!open_ghost.empty()) throw std::invalid_argument("Open tetrahedral boundary edge");
    Matrix out_faces(facets.size(),3), owners(facets.size(),2), neighbors(n,4);
    for(int i=0;i<static_cast<int>(facets.size());++i) {
        const auto& f=facets[i];
        for(int j=0;j<3;++j) out_faces(i,j)=f.oriented[j];
        owners(i,0)=f.first.row; owners(i,1)=f.second.row;
    }
    for(int r=0;r<n;++r) for(int s=0;s<4;++s) {
        const auto mirror=tds.mirror_facet({refs[r],native_slot({r,s})});
        const int other=cell_ids.at(std::addressof(*mirror.first));
        neighbors(r,s)=other<n ? other : -1;
    }

    // 逐条原始边遍历 CGAL 的有序单元环；核对计数避免把不连通的边星静默当成一个扇区。
    std::map<Edge,EdgeStar> stars;
    for(int r=0;r<static_cast<int>(cells.size());++r) for(int i=0;i<4;++i) for(int j=i+1;j<4;++j) {
        int a=i,b=j;
        if(cells[r][a]>cells[r][b]) std::swap(a,b);
        const Edge e{cells[r][a],cells[r][b]};
        const auto it=stars.emplace(e,EdgeStar{{r,a},b}).first;
        ++it->second.count;
    }
    const auto edge_count=static_cast<Eigen::Index>(std::count_if(stars.begin(),stars.end(),
                                            [ghost](const auto& item){return item.first[1]!=ghost;}));
    Matrix edges(edge_count,2);
    Vector offsets(edge_count+1), out_stars(n*6);
    int edge_row=0, cursor=0;
    for(const auto& [e,s]:stars) {
        const auto start=tds.incident_cells(refs[s.seed.row],s.seed.slot,s.second);
        auto current=start;
        std::vector<int> ring;
        ring.reserve(s.count);
        do {
            ring.push_back(cell_ids.at(std::addressof(*current)));
            if(static_cast<int>(ring.size())>s.count) throw std::invalid_argument("Invalid tetrahedral edge star");
            ++current;
        } while(current!=start);
        if(static_cast<int>(ring.size())!=s.count) throw std::invalid_argument("Disconnected tetrahedral edge star");
        if(e[1]==ghost) continue;
        edges(edge_row,0)=e[0]; edges(edge_row,1)=e[1];
        offsets[edge_row++]=cursor;
        const auto last_ghost=std::find_if(ring.begin(),ring.end(),[n](int r){return r>=n;});
        if(last_ghost==ring.end()) std::rotate(ring.begin(),std::min_element(ring.begin(),ring.end()),ring.end());
        else {
            auto start_finite=last_ghost;
            do {
                ++start_finite;
                if(start_finite==ring.end()) start_finite=ring.begin();
            } while(*start_finite>=n);
            std::rotate(ring.begin(),start_finite,ring.end());
        }
        for(int r:ring) if(r<n) out_stars[cursor++]=r;
    }
    offsets[edge_count]=cursor;
    return {std::move(out_faces),std::move(owners),std::move(cell_facets),std::move(neighbors),
            std::move(edges),std::move(offsets),std::move(out_stars)};
}
}

NB_MODULE(_tetrahedral_complex,m)
{
    m.def("build",&build,nb::call_guard<nb::gil_scoped_release>());
}
