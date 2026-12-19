// CGAL 线性胞腔复形：六面体面拼合与有向原始索引关联。
#include "compas.h"
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Linear_cell_complex_for_combinatorial_map.h>
#include <CGAL/Linear_cell_complex_traits.h>
#include <algorithm>
#include <array>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {
using Kernel=CGAL::Exact_predicates_exact_constructions_kernel;
using Point=Kernel::Point_3;
using LCC=CGAL::Linear_cell_complex_for_combinatorial_map<3,3,CGAL::Linear_cell_complex_traits<3,Kernel>>;
using Dart=LCC::Dart_descriptor;
using Vertices=compas::RowMatrixXd;
using Ids=compas::RowMatrixXi;
using Corners=std::array<int,8>;
using Quad=std::array<int,4>;
constexpr int limit=(std::numeric_limits<int>::max)();
constexpr std::array<Quad,6> patterns{{
    {0,3,2,1},{4,5,6,7},{0,1,5,4},{1,2,6,5},{2,3,7,6},{3,0,4,7}
}};
struct Facet {
    Quad outward;
    int owner, neighbor=-1;
};
Quad key(Quad f) { std::sort(f.begin(),f.end()); return f; }

bool opposite(const Quad& a,const Quad& b)
{
    for (int offset=0;offset<4;++offset) {
        bool same=true;
        for (int i=0;i<4;++i) if (a[i]!=b[(offset+4-i)%4]) same=false;
        if (same) return true;
    }
    return false;
}

void validate_face(const Quad& face,const Corners& corners,const std::vector<Point>& vertices)
{
    const auto& a=vertices[face[0]], &b=vertices[face[1]], &c=vertices[face[2]], &d=vertices[face[3]];
    if (CGAL::collinear(a,b,c) || !CGAL::coplanar(a,b,c,d))
        throw std::invalid_argument("Hexahedral facets must be planar and nondegenerate");
    const auto normal=CGAL::cross_product(b-a,c-a);
    for (int i=0;i<4;++i) {
        const auto& p=vertices[face[i]], &q=vertices[face[(i+1)%4]], &r=vertices[face[(i+2)%4]];
        if (CGAL::scalar_product(normal,CGAL::cross_product(q-p,r-p))<=0)
            throw std::invalid_argument("Hexahedral quadrilateral facets must be strictly convex");
    }
    for (int v:corners)
        if (std::find(face.begin(),face.end(),v)==face.end()
            && CGAL::orientation(a,b,c,vertices[v])!=CGAL::NEGATIVE)
            throw std::invalid_argument("Hexahedra must be convex with outward right-handed connectivity");
}

using Result=std::tuple<Ids,Ids,Ids,Ids,Eigen::VectorXi>;
Result build(const Vertices& vertices,const Ids& cells)
{
    if (vertices.cols()!=3 || vertices.rows()>limit || !vertices.allFinite()
        || cells.cols()!=8 || cells.rows()>limit/24)
        throw std::invalid_argument("Expected finite (N,3) points and (M,8) hexahedra within index capacity");
    if (!cells.rows()) {
        if (vertices.rows()) throw std::invalid_argument("Unused source vertex");
        return {Ids(0,4),Ids(0,6),Ids(0,6),Ids(0,2),Eigen::VectorXi(0)};
    }
    if (cells.minCoeff()<0 || cells.maxCoeff()>=vertices.rows())
        throw std::invalid_argument("Hexahedron vertex index out of range");
    std::vector<Point> points;
    points.reserve(vertices.rows());
    std::map<Point,int> point_id;
    for (Eigen::Index i=0;i<vertices.rows();++i) {
        points.emplace_back(vertices(i,0),vertices(i,1),vertices(i,2));
        if (!point_id.emplace(points.back(),static_cast<int>(i)).second)
            throw std::invalid_argument("Coincident source coordinates need one shared vertex index");
    }
    std::vector<bool> used(points.size(),false);
    std::vector<Corners> hex;
    hex.reserve(cells.rows());
    std::set<Corners> cell_keys;
    std::map<Quad,int> face_index;
    std::vector<Facet> facets;
    Ids cell_facets(cells.rows(),6), signs(cells.rows(),6);
    int pairs=0;
    for (int row=0;row<cells.rows();++row) {
        Corners ids;
        for (int j=0;j<8;++j) { ids[j]=cells(row,j); used[ids[j]]=true; }
        auto ordered=ids;
        std::sort(ordered.begin(),ordered.end());
        if (std::adjacent_find(ordered.begin(),ordered.end())!=ordered.end())
            throw std::invalid_argument("Each hexahedron must have eight distinct vertices");
        if (!cell_keys.insert(ordered).second) throw std::invalid_argument("Duplicate hexahedron");
        hex.push_back(ids);
        for (int local=0;local<6;++local) {
            Quad oriented;
            for (int j=0;j<4;++j) oriented[j]=ids[patterns[local][j]];
            validate_face(oriented,ids,points);
            auto [it,inserted]=face_index.emplace(key(oriented),static_cast<int>(facets.size()));
            const int id=it->second;
            if (inserted) facets.push_back({oriented,row});
            else {
                auto& face=facets[id];
                if (face.neighbor!=-1) throw std::invalid_argument("More than two hexahedra share a facet");
                if (!opposite(face.outward,oriented))
                    throw std::invalid_argument("Shared hexahedral facets must have opposite cyclic orientation");
                face.neighbor=row;
                ++pairs;
            }
            cell_facets(row,local)=id;
            signs(row,local)=inserted?1:-1;
        }
    }
    if (std::find(used.begin(),used.end(),false)!=used.end())
        throw std::invalid_argument("Unused source vertex");

    LCC lcc;
    std::vector<std::array<Dart,6>> source_darts(cells.rows());
    std::map<Dart,int> owner;
    for (int c=0;c<cells.rows();++c) {
        const auto& i=hex[c];
        // 从标准上下两环顺序转换到 CGAL make_hexahedron 的顶点约定。
        const auto root=lcc.make_hexahedron(points[i[0]],points[i[1]],points[i[2]],points[i[3]],
            points[i[7]],points[i[4]],points[i[5]],points[i[6]]);
        std::array<bool,6> found{};
        auto range=lcc.one_dart_per_incident_cell<2,3>(root);
        for (auto it=range.begin();it!=range.end();++it) {
            const Dart start=it;
            Dart current=start;
            Quad face;
            for (int j=0;j<4;++j) {
                face[j]=point_id.at(lcc.point(current));
                owner.emplace(current,c);
                current=lcc.next(current);
            }
            if (current!=start) throw std::runtime_error("CGAL generated a nonquadrilateral face");
            const int fid=face_index.at(key(face));
            for (int j=0;j<6;++j) {
                if (cell_facets(c,j)!=fid) continue;
                if (found[j]) throw std::runtime_error("Repeated CGAL volume facet");
                source_darts[c][j]=start;
                found[j]=true;
            }
        }
        if (std::find(found.begin(),found.end(),false)!=found.end())
            throw std::runtime_error("CGAL lost a source volume facet");
    }

    if (lcc.sew3_same_facets()!=static_cast<unsigned>(pairs) || !lcc.is_valid())
        throw std::runtime_error("Native hexahedral facet sewing did not match checked incidence");
    for (int c=0;c<cells.rows();++c) for (int j=0;j<6;++j) {
        const auto d=source_darts[c][j];
        const auto& f=facets[cell_facets(c,j)];
        const int expected=f.owner==c?f.neighbor:f.owner;
        if (lcc.is_free<3>(d)!=(expected==-1)
            || (expected!=-1 && owner.at(lcc.beta<3>(d))!=expected))
            throw std::runtime_error("Unexpected native sewn volume adjacency");
    }

    // 不约定仅按坐标自动焊接边/点：若原始索引的星形邻域没有经由面接合，
    // CGAL 会保留多个不同胞腔，不能假称它们是单个顶点/边。
    std::set<int> native_vertices;
    auto vertices_range=lcc.one_dart_per_cell<0>();
    for (auto it=vertices_range.begin();it!=vertices_range.end();++it)
        if (!native_vertices.insert(point_id.at(lcc.point(it))).second)
            throw std::invalid_argument("Disconnected stellar neighborhood at a source vertex");
    std::set<std::pair<int,int>> native_edges;
    auto edges_range=lcc.one_dart_per_cell<1>();
    for (auto it=edges_range.begin();it!=edges_range.end();++it) {
        const Dart d=it;
        const int a=point_id.at(lcc.point(d)), b=point_id.at(lcc.point(lcc.other_extremity(d)));
        if (!native_edges.emplace((std::min)(a,b),(std::max)(a,b)).second)
            throw std::invalid_argument("Disconnected stellar neighborhood at a source edge");
    }

    Ids out_faces(facets.size(),4), out_owners(facets.size(),2);
    Eigen::VectorXi boundary(facets.size()-pairs);
    int at=0;
    for (std::size_t i=0;i<facets.size();++i) {
        const auto& f=facets[i];
        for (int j=0;j<4;++j) out_faces(i,j)=f.outward[j];
        out_owners.row(i)<<f.owner,f.neighbor;
        if (f.neighbor==-1) boundary(at++)=static_cast<int>(i);
    }
    return {std::move(out_faces),std::move(cell_facets),std::move(signs),std::move(out_owners),std::move(boundary)};
}
}

NB_MODULE(_hexahedral_complex,m)
{
    m.def("build",&build,"vertices"_a,"cells"_a,nb::call_guard<nb::gil_scoped_release>());
}
