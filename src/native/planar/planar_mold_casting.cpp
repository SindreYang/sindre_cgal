// CGAL 单模平移铸造：脱模方向和原始轮廓出口边。
#include "planar_polygons.h"
#include <CGAL/Set_movable_separability_2/Single_mold_translational_casting/is_pullout_direction.h>
#include <CGAL/Set_movable_separability_2/Single_mold_translational_casting/top_edges.h>
#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <map>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {
namespace Mold=CGAL::Set_movable_separability_2::Single_mold_translational_casting;
using planar::Matrix;
using planar::Ring;
using planar::Kernel;
using Point=Kernel::Point_2;
using Direction=Kernel::Direction_2;
using Edge=Ring::Edge_const_iterator;
using Ids=Eigen::VectorXi;
using Int=compas::RowMatrixXi;
using Arc=std::pair<Direction,Direction>;
using Entry=std::pair<Edge,Arc>;
constexpr int limit=(std::numeric_limits<int>::max)();

Ring read_polygon(const Matrix& polygon)
{
    if (polygon.cols()!=2 || polygon.rows()<3 || polygon.rows()>limit || !polygon.allFinite())
        throw std::invalid_argument("Expected a finite planar polygon with at least three vertices");
    Ring p;
    auto count=polygon.rows();
    if (polygon.row(0)==polygon.row(count-1)) --count;
    if (count<3) throw std::invalid_argument("Expected at least three distinct polygon vertices");
    for (Eigen::Index i=0;i<count;++i) p.push_back(Point(polygon(i,0),polygon(i,1)));
    if (!p.is_simple() || p.orientation()==CGAL::COLLINEAR)
        throw std::invalid_argument("Mold casting requires a simple nonzero-area polygon");
    for (std::size_t i=0;i<p.size();++i)
        if (CGAL::collinear(p[i],p[(i+1)%p.size()],p[(i+2)%p.size()]))
            throw std::invalid_argument("Mold casting does not accept three consecutive collinear vertices");
    return p;
}

std::vector<Entry> native_ranges(const Ring& polygon,CGAL::Orientation orientation)
{
    std::vector<Entry> out;
    Mold::top_edges(polygon,std::back_inserter(out),orientation);
    return out;
}

std::tuple<Ids,Matrix,Int> ranges(const Matrix& input)
{
    const auto polygon=read_polygon(input);
    const auto entries=native_ranges(polygon,polygon.orientation());
    std::vector<std::size_t> perm(entries.size());
    std::vector<int> row_ids(entries.size());
    for (std::size_t i=0;i<entries.size();++i) {
        perm[i]=i;
        row_ids[i]=static_cast<int>(std::distance(polygon.edges_begin(),entries[i].first));
    }
    std::stable_sort(perm.begin(),perm.end(),[&](std::size_t a,std::size_t b){ return row_ids[a]<row_ids[b]; });

    // CGAL 的方向端点都是原多边形的有向边。提供可精确复原端点的引用。
    std::map<Direction,std::pair<int,int>> reference;
    int id=0;
    for (auto edge=polygon.edges_begin();edge!=polygon.edges_end();++edge,++id) {
        const Direction d=edge->direction();
        reference.emplace(d,std::pair{id,1});
        reference.emplace(-d,std::pair{id,-1});
    }
    Ids edges(entries.size());
    Matrix directions(entries.size(),4);
    Int endpoints(entries.size(),4);
    for (std::size_t i=0;i<perm.size();++i) {
        const auto k=perm[i];
        edges(i)=row_ids[k];
        const auto& [a,b]=entries[k].second;
        for (int j=0;j<2;++j) {
            const auto& d=j?b:a;
            const auto x=d.dx(),y=d.dy();
            const auto scale=(std::max)(CGAL::abs(x),CGAL::abs(y));
            directions(i,2*j)=CGAL::to_double(x/scale);
            directions(i,2*j+1)=CGAL::to_double(y/scale);
            const auto iter=reference.find(d);
            if (iter==reference.end())
                throw std::runtime_error("CGAL returned a range boundary without a source edge");
            endpoints(i,2*j)=iter->second.first;
            endpoints(i,2*j+1)=iter->second.second;
        }
    }
    if (!directions.allFinite())
        throw std::runtime_error("Invalid float64 pullout direction");
    return {std::move(edges),std::move(directions),std::move(endpoints)};
}

Ids query(const Matrix& input,const Matrix& queries)
{
    if (queries.cols()!=2 || queries.rows()>limit || !queries.allFinite())
        throw std::invalid_argument("Expected finite (N,2) pullout direction vectors");
    const auto polygon=read_polygon(input);
    const auto orientation=polygon.orientation();
    const auto entries=native_ranges(polygon,orientation);
    Kernel kernel;
    const auto between=kernel.counterclockwise_in_between_2_object();
    Ids edges=Ids::Constant(queries.rows(),-1);
    for (Eigen::Index i=0;i<queries.rows();++i) {
        if (queries(i,0)==0. && queries(i,1)==0.)
            throw std::invalid_argument("Pullout directions must be nonzero");
        const Direction d(queries(i,0),queries(i,1));
        for (const auto& [edge,arc]:entries) {
            const auto& [first,last]=arc;
            if (d!=first && d!=last && (first==last || !between(d,last,first))) continue;
            // 使用明确接受出口边的重载。6.2.1 的自动选边重载会跳过首边。
            if (!Mold::is_pullout_direction(polygon,edge,d,orientation,kernel))
                throw std::runtime_error("CGAL pullout arc and exact direction predicate disagree");
            edges(i)=static_cast<int>(std::distance(polygon.edges_begin(),edge));
            break;
        }
    }
    return edges;
}
}

NB_MODULE(_planar_mold_casting,m)
{
    m.def("ranges",&ranges,nb::call_guard<nb::gil_scoped_release>());
    m.def("query",&query,nb::call_guard<nb::gil_scoped_release>());
}
