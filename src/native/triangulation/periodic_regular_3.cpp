// 精确三维正则周期剖分：权重、原始代表点、隐藏点及逐角周期偏移。
#include "periodic_delaunay.h"
#include <CGAL/Periodic_3_regular_triangulation_3.h>
#include <CGAL/Periodic_3_regular_triangulation_traits_3.h>
#include <array>
#include <map>
#include <set>
#include <stdexcept>
#include <vector>

namespace {
using namespace periodic;
using P=K::Point_3;
using W=K::Weighted_point_3;
using Tr=CGAL::Periodic_3_regular_triangulation_3<CGAL::Periodic_3_regular_triangulation_traits_3<K>>;
struct Site { int row; K::FT weight; };

auto regularize(const Matrix& rows, Eigen::Ref<const Eigen::VectorXd> weights,
                const Eigen::Vector3d& origin, double period)
{
    const auto limit=(std::numeric_limits<int>::max)();
    if (rows.cols()!=3 || rows.rows()==0 || rows.rows()>limit || !rows.allFinite()
        || weights.rows()!=rows.rows() || !weights.allFinite()
        || !origin.allFinite() || !std::isfinite(period) || period<=0.)
        throw std::invalid_argument("Expected finite nonempty (N,3) periodic points, N weights and a positive finite period");

    const K::FT side(period), side_squared=side*side;
    const K::FT true_limit=side_squared/K::FT(64);
    std::map<P,Site,K::Less_xyz_3> unique;
    std::vector<P> every_point;
    every_point.reserve(rows.rows());
    for (int i=0;i<rows.rows();++i) {
        std::array<K::FT,3> c;
        for (int a=0;a<3;++a) {
            c[a]=(K::FT(rows(i,a))-K::FT(origin(a)))/side;
            if (c[a]<0 || c[a]>=1)
                throw std::invalid_argument("Point outside half-open periodic cell");
        }
        const P p(c[0],c[1],c[2]);
        const K::FT w(weights(i));
        if (w<0 || w>=true_limit)
            throw std::invalid_argument("Periodic weight must satisfy 0 <= weight < period**2 / 64");
        const auto [it,inserted]=unique.try_emplace(p,Site{i,w/side_squared});
        if (!inserted && w/side_squared>it->second.weight)
            it->second=Site{i,w/side_squared};
        every_point.push_back(p);
    }
    std::vector<W> input;
    input.reserve(unique.size());
    for (const auto& [p,site]:unique) input.emplace_back(p,site.weight);
    Tr tr;
    tr.insert(input.begin(),input.end());
    if (!tr.is_valid() || tr.number_of_vertices()==0 || tr.number_of_vertices()>unique.size())
        throw std::runtime_error("Invalid CGAL periodic regular triangulation");
    const auto count=tr.number_of_cells();
    if (count==0 || count>static_cast<std::size_t>(limit))
        throw std::runtime_error("Invalid periodic regular tetrahedron count or index capacity");
    Indices cell(count,4), off(count,12);
    Eigen::VectorXi representatives(rows.rows()), hidden(rows.rows());
    hidden.setOnes();
    for (Eigen::Index i=0;i<rows.rows();++i) representatives(i)=unique.at(every_point[i]).row;
    std::set<int> visible;
    Eigen::Index r=0;
    for (auto it=tr.periodic_tetrahedra_begin(Tr::UNIQUE);it!=tr.periodic_tetrahedra_end(Tr::UNIQUE);++it) {
        if (r>=cell.rows()) throw std::runtime_error("CGAL returned unexpected periodic tetrahedron count");
        const auto simplex=*it;
        std::array<P,4> world;
        for (int i=0;i<4;++i) {
            const auto wp=simplex[i].first;
            const auto shift=simplex[i].second;
            const auto p=wp.point();
            const auto s=unique.find(p);
            if (s==unique.end() || s->second.weight!=wp.weight())
                throw std::runtime_error("CGAL periodic cell references an unknown weighted site");
            cell(r,i)=s->second.row;
            visible.insert(cell(r,i));
            hidden(cell(r,i))=0;
            for (int a=0;a<3;++a) off(r,3*i+a)=shift[a];
            world[i]=P(p.x()+shift[0],p.y()+shift[1],p.z()+shift[2]);
        }
        const auto sign=CGAL::orientation(world[0],world[1],world[2],world[3]);
        if (sign==CGAL::COPLANAR)
            throw std::runtime_error("CGAL produced a degenerate periodic regular tetrahedron");
        if (sign==CGAL::NEGATIVE) {
            std::swap(cell(r,0),cell(r,1));
            for (int a=0;a<3;++a) std::swap(off(r,a),off(r,3+a));
        }
        ++r;
    }
    if (r!=cell.rows() || visible.size()!=tr.number_of_vertices())
        throw std::runtime_error("CGAL periodic tetrahedra and visible sites disagree");
    return std::make_tuple(std::move(cell),std::move(off),std::move(representatives),std::move(hidden));
}
}

NB_MODULE(_periodic_regular_3,m) { m.def("triangulate",&regularize); }
