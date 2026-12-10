// CGAL 自适应四叉树/八叉树：格子、层级与原始点的叶节点。
#include "compas.h"
#include <CGAL/Exact_rational.h>
#include <CGAL/Orthtree.h>
#include <CGAL/Orthtree_traits_point.h>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/property_map.h>
#include <algorithm>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

namespace {
using Mat = compas::RowMatrixXd;
using Int = compas::RowMatrixXi;
using Index = Eigen::VectorXi;
using K = CGAL::Simple_cartesian<CGAL::Exact_rational>;
using Result = std::tuple<Mat,Index,Int,Index>;

template<int D>
Result partition(const Mat& xyz,int max_depth,int bucket)
{
    using Point = std::conditional_t<D==2,K::Point_2,K::Point_3>;
    using Entry = std::pair<Point,int>;
    using Entries = std::vector<Entry>;
    using Map = CGAL::First_of_pair_property_map<Entry>;
    using Traits = CGAL::Orthtree_traits_point<K,Entries,Map,false,D>;
    using Tree = CGAL::Orthtree<Traits>;
    constexpr int degree = 1 << D;
    constexpr int limit = (std::numeric_limits<int>::max)();
    if (!xyz.rows()) return {Mat(0,2*D),Index(0),Int(0,degree),Index(0)};

    Entries input;
    input.reserve(xyz.rows());
    for (Eigen::Index i=0;i<xyz.rows();++i) {
        if constexpr (D == 2) input.emplace_back(Point(xyz(i,0),xyz(i,1)),static_cast<int>(i));
        else input.emplace_back(Point(xyz(i,0),xyz(i,1),xyz(i,2)),static_cast<int>(i));
    }
    Tree tree(input,Map{});
    std::size_t count=1;
    tree.refine([&](std::size_t node,const Tree& t) {
        if (t.depth(node)>=static_cast<std::size_t>(max_depth)
            || t.data(node).size()<=static_cast<std::size_t>(bucket))
            return false;

        // 重复坐标视为独立输入行，但全相同的叶无需反复产生空子格。
        const auto& contents=t.data(node);
        const auto first=contents.begin();
        if (std::all_of(first,contents.end(),[&](const auto& p){ return p.first==first->first; }))
            return false;
        if (count>static_cast<std::size_t>(limit-degree))
            throw std::overflow_error("Too many Orthtree nodes for int32 indices");
        count+=degree;
        return true;
    });

    Mat bounds(count,2*D);
    Index parent(count), point_leaf=Index::Constant(xyz.rows(),-1);
    Int children=Int::Constant(count,degree,-1);
    for (std::size_t node=0;node<count;++node) {
        const auto box=tree.bbox(node);
        for (int d=0;d<D;++d) {
            bounds(node,d)=CGAL::to_double((box.min)()[d]);
            bounds(node,D+d)=CGAL::to_double((box.max)()[d]);
        }
        parent(node)=node?static_cast<int>(tree.parent(node)):-1;
        if (!tree.is_leaf(node)) {
            for (int i=0;i<degree;++i) children(node,i)=static_cast<int>(tree.child(node,i));
        } else {
            for (const auto& item:tree.data(node)) {
                if (point_leaf(item.second)!=-1)
                    throw std::runtime_error("CGAL assigned a point to multiple leaves");
                point_leaf(item.second)=static_cast<int>(node);
            }
        }
    }
    if (!bounds.allFinite() || (bounds.leftCols(D).array()>bounds.rightCols(D).array()).any()
        || (point_leaf.array()<0).any())
        throw std::runtime_error("Invalid Orthtree bounds or point assignment");
    for (Eigen::Index row=0;row<xyz.rows();++row) {
        const auto node=point_leaf(row);
        if ((xyz.row(row).array()<bounds.row(node).leftCols(D).array()).any()
            || (xyz.row(row).array()>bounds.row(node).rightCols(D).array()).any())
            throw std::runtime_error("An Orthtree leaf lost a point after conversion to float64");
    }
    return {std::move(bounds),std::move(parent),std::move(children),std::move(point_leaf)};
}

Result build(const Mat& points,int max_depth,int bucket)
{
    if (max_depth<0 || max_depth>30 || bucket<1 || points.rows()>(std::numeric_limits<int>::max)()
        || !points.allFinite() || (points.cols()!=2 && points.cols()!=3))
        throw std::invalid_argument("Expected finite Nx2/Nx3 points, depth in [0,30] and positive bucket size");
    return points.cols()==2?partition<2>(points,max_depth,bucket):partition<3>(points,max_depth,bucket);
}
}

NB_MODULE(_point_orthtree,m)
{
    m.def("build",&build,"points"_a,"max_depth"_a,"max_points"_a,
          nb::call_guard<nb::gil_scoped_release>());
}
