// 现代 CGAL 动态维 Triangulation：精确抛物面上壳的最远点 Delaunay。
#include "compas.h"
#include <CGAL/Epeck_d.h>
#include <CGAL/Triangulation.h>
#include <algorithm>
#include <cstdint>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <vector>

namespace {
using Kernel=CGAL::Epeck_d<CGAL::Dynamic_dimension_tag>;
using Tri=CGAL::Triangulation<Kernel>;
using FT=Kernel::FT;
using Matrix=compas::RowMatrixXi;
using Labels=Eigen::VectorXi;
using I64Rows=Eigen::Matrix<std::int64_t,Eigen::Dynamic,Eigen::Dynamic,Eigen::RowMajor>;
constexpr int limit=(std::numeric_limits<int>::max)();

// int64 先拆成两个可准确表示的整数部分，避免构造器通过 double 丢掉低位。
FT exact_integer(std::int64_t x)
{
    constexpr std::int64_t base=1LL<<32;
    return FT(static_cast<double>(x/base))*FT(static_cast<double>(base))+
           FT(static_cast<double>(x%base));
}

template<class Value> FT exact_value(Value x)
{
    if constexpr (std::is_same_v<Value,std::int64_t>) return exact_integer(x);
    else return FT(x);
}

template<class Rows>
std::tuple<Matrix,Labels> furthest(const Rows& points)
{
    if (points.cols()<4 || points.cols()>8 || points.rows()>limit
        || points.rows()<points.cols()+1 || !points.allFinite())
        throw std::invalid_argument("Expected finite (N,D) points, 4 <= D <= 8 and N >= D+1");
    const int d=static_cast<int>(points.cols());
    Tri triangulation(d+1);
    Kernel projected(d);
    auto project_construct=projected.construct_point_d_object();
    auto lift_construct=triangulation.geom_traits().construct_point_d_object();
    const auto lifted_orientation=triangulation.geom_traits().orientation_d_object();
    const auto projected_orientation=projected.orientation_d_object();
    std::vector<FT> coordinates(d+1);
    std::vector<Kernel::Point_d> projection;
    projection.reserve(points.rows());
    Tri::Vertex_handle hint;
    std::map<Tri::Vertex_handle,int> ids;
    Labels representatives(points.rows());
    for(int i=0;i<points.rows();++i) {
        FT squared(0);
        for(int j=0;j<d;++j) {
            coordinates[j]=exact_value(points(i,j));
            squared+=coordinates[j]*coordinates[j];
        }
        coordinates[d]=squared;
        projection.push_back(project_construct(coordinates.begin(),coordinates.begin()+d));
        const auto p=lift_construct(coordinates.begin(),coordinates.end());
        hint=hint==Tri::Vertex_handle()?triangulation.insert(p):triangulation.insert(p,hint);
        const auto it=ids.emplace(hint,i).first;
        representatives(i)=it->second;
    }
    const int rank=triangulation.current_dimension();
    if(rank<d) throw std::invalid_argument("Input does not span the ambient dimension");

    std::map<std::vector<int>,std::vector<int>> out;
    std::vector<int> cells;
    std::vector<Kernel::Point_d> samples, projected_points;
    auto append=[&](std::vector<int> simplex) {
        projected_points.clear();
        std::sort(simplex.begin(),simplex.end());
        auto key=simplex;
        for(int source:simplex) projected_points.push_back(projection[source]);
        const auto orientation=projected_orientation(projected_points.begin(),projected_points.end());
        if(orientation==CGAL::ZERO) return false;
        if(orientation==CGAL::NEGATIVE) std::swap(simplex[d-1],simplex[d]);
        out.emplace(std::move(key),std::move(simplex));
        return true;
    };

    for(auto f=triangulation.full_cells_begin();f!=triangulation.full_cells_end();++f) {
        if(triangulation.is_infinite(f)) continue;
        // 抬升秩恰好等于 D 时，若原空间满秩，所有点共球，任意剖分也是最远点剖分。
        if(rank==d) {
            cells.clear();
            for(int j=0;j<=d;++j) cells.push_back(ids.at(f->vertex(j)));
            if(!append(cells)) throw std::invalid_argument("Input points lie in a proper affine subspace");
            continue;
        }
        for(int s=0;s<=rank;++s) {
            if(!triangulation.is_infinite(f->neighbor(s))) continue;
            cells.clear();
            samples.clear();
            for(int j=0;j<=rank;++j) if(j!=s) {
                samples.push_back(f->vertex(j)->point());
                cells.push_back(ids.at(f->vertex(j)));
            }
            const auto& a=samples.front();
            for(int j=0;j<=d;++j) coordinates[j]=a.cartesian(j);
            coordinates[d]+=FT(1);
            samples.push_back(lift_construct(coordinates.begin(),coordinates.end()));
            const auto positive_z=lifted_orientation(samples.begin(),samples.end());
            if(positive_z==CGAL::ZERO) continue;  // 垂直壳面没有满维投影。
            samples.back()=f->vertex(s)->point();
            const auto inward=lifted_orientation(samples.begin(),samples.end());
            if(inward==CGAL::ZERO) throw std::runtime_error("Degenerate lifted full cell");
            if(positive_z!=inward && !append(cells))
                throw std::runtime_error("Inconsistent projection of upper hull facet");
        }
    }
    if(out.empty()) throw std::invalid_argument("Input points lie in a proper affine subspace");
    if(out.size()>static_cast<std::size_t>(limit)) throw std::overflow_error("Too many furthest-site cells");
    Matrix simplices(out.size(),d+1);
    Eigen::Index row=0;
    for(const auto& [key,indices]:out) {
        for(int j=0;j<=d;++j) simplices(row,j)=indices[j];
        ++row;
    }
    return {std::move(simplices),std::move(representatives)};
}
}

NB_MODULE(_furthest_delaunay_nd,m)
{
    m.def("integer",&furthest<I64Rows>,nb::call_guard<nb::gil_scoped_release>());
    m.def("floating",&furthest<compas::RowMatrixXd>,nb::call_guard<nb::gil_scoped_release>());
}
