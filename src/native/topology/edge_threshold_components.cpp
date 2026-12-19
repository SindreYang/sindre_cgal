// CGAL 并查集与精确边长度：在调用方指定的几何图上分组。
#include "compas.h"
#include <CGAL/Exact_rational.h>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/Union_find.h>
#include <algorithm>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <vector>

namespace {
using R=CGAL::Exact_rational;
using K=CGAL::Simple_cartesian<R>;
using Points=Eigen::Ref<const compas::RowMatrixXd>;
using Edges=Eigen::Ref<const compas::RowMatrixXi>;
using Mat=compas::RowMatrixXi;
using Forest=CGAL::Union_find<int>;
using Handle=Forest::handle;
constexpr int max_int=(std::numeric_limits<int>::max)();

void snapshot(Forest& groups,const std::vector<Handle>& handles, Mat& labels,Mat& sizes,int row)
{
    std::vector<int> first(handles.size(),-1);
    for (std::size_t i=0;i<handles.size();++i) {
        const auto root=groups.find(handles[i]);
        const int internal=*root;
        if (first[internal]==-1) first[internal]=static_cast<int>(i);
        labels(row,i)=first[internal];
        sizes(row,i)=static_cast<int>(groups.size(root));
    }
}

template<class Bound,class Distance>
std::tuple<Mat,Mat> solve(Edges edges,const Eigen::VectorXd& radii,int n,Distance distance,Bound squared)
{
    Mat labels(radii.size(),n),sizes(radii.size(),n);
    if (!radii.size() || !n) return {std::move(labels),std::move(sizes)};
    Forest groups;
    std::vector<Handle> handles;
    handles.reserve(n);
    for (int i=0;i<n;++i) handles.push_back(groups.make_set(i));
    if (radii.size()==1) {
        const auto cap=squared(radii(0));
        for (Eigen::Index e=0;e<edges.rows();++e) {
            const int a=edges(e,0),b=edges(e,1);
            if (a!=b && !groups.same_set(handles[a],handles[b]) && distance(a,b)<=cap)
                groups.unify_sets(handles[a],handles[b]);
        }
        snapshot(groups,handles,labels,sizes,0);
    } else {
        struct WeightedEdge { int a,b; R length2; };
        std::vector<WeightedEdge> graph;
        graph.reserve(edges.rows());
        for (Eigen::Index e=0;e<edges.rows();++e) {
            const int a=edges(e,0),b=edges(e,1);
            if (a!=b) graph.push_back({a,b,distance(a,b)});
        }
        std::sort(graph.begin(),graph.end(),[](const auto& a,const auto& b){return a.length2<b.length2;});
        std::vector<int> order(radii.size());
        std::iota(order.begin(),order.end(),0);
        std::stable_sort(order.begin(),order.end(),[&](int a,int b){return radii(a)<radii(b);});
        std::size_t next=0;
        int previous=-1;
        for (int row:order) {
            if (previous!=-1 && radii(row)==radii(previous)) {
                labels.row(row)=labels.row(previous);
                sizes.row(row)=sizes.row(previous);
                continue;
            }
            const auto cap=squared(radii(row));
            while (next<graph.size() && graph[next].length2<=cap) {
                groups.unify_sets(handles[graph[next].a],handles[graph[next].b]);
                ++next;
            }
            snapshot(groups,handles,labels,sizes,row);
            previous=row;
        }
    }
    return {std::move(labels),std::move(sizes)};
}

template<int D>
std::tuple<Mat,Mat> components(Points vertices,Edges edges,const Eigen::VectorXd& radii)
{
    using Point=std::conditional_t<D==2,K::Point_2,K::Point_3>;
    std::vector<Point> points;
    points.reserve(vertices.rows());
    for (Eigen::Index i=0;i<vertices.rows();++i) {
        if constexpr(D==2) points.emplace_back(vertices(i,0),vertices(i,1));
        else points.emplace_back(vertices(i,0),vertices(i,1),vertices(i,2));
    }
    const auto distance=[&](int a,int b) {return CGAL::squared_distance(points[a],points[b]);};
    const auto squared=[](double r) -> R {const R x(r); return x*x;};
    return solve(edges,radii,static_cast<int>(vertices.rows()),distance,squared);
}

std::tuple<Mat,Mat> compute(Points vertices,Edges edges,const Eigen::VectorXd& radii)
{
    if ((vertices.cols()!=2 && vertices.cols()!=3) || vertices.rows()>max_int || !vertices.allFinite()
        || edges.cols()!=2 || edges.rows()>max_int || !radii.allFinite() || radii.size()>max_int
        || (radii.array()<0.).any()
        || (vertices.rows() && radii.size()>max_int/vertices.rows()))
        throw std::invalid_argument("Expected finite 2D/3D points, edge pairs and nonnegative thresholds within index capacity");
    if (edges.size() && (edges.minCoeff()<0 || edges.maxCoeff()>=vertices.rows()))
        throw std::invalid_argument("Geometric edge index out of range");
    if (!radii.size() || !vertices.rows())
        return {Mat(radii.size(),vertices.rows()),Mat(radii.size(),vertices.rows())};
    return vertices.cols()==2?components<2>(vertices,edges,radii):components<3>(vertices,edges,radii);
}
}

NB_MODULE(_edge_threshold_components,m)
{
    m.def("compute",&compute,"vertices"_a,"edges"_a,"radii"_a,nb::call_guard<nb::gil_scoped_release>());
}
