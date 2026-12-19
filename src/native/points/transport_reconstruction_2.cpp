// CGAL 二维最优传输重建，控制折叠预算并保留线边和孤立点。
#include "compas.h"
#include <CGAL/Optimal_transportation_reconstruction_2.h>
#include <CGAL/Random.h>
#include <CGAL/property_map.h>
#include <nanobind/stl/optional.h>
#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <set>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

namespace {
using K = compas::Kernel;
using P = K::Point_2;
using Base = CGAL::Optimal_transportation_reconstruction_2<K,
             CGAL::First_of_pair_property_map<std::pair<P,double>>,
             CGAL::Second_of_pair_property_map<std::pair<P,double>>>;

class Bounded_otr : public Base
{
public:
    Bounded_otr(const std::vector<std::pair<P,double>>& data,unsigned relocation,
                unsigned sample_size,bool use_flip,double relevance,
                std::optional<unsigned> random_seed)
        : Base(data, {}, {}, sample_size, use_flip, relocation)
    {
        // 6.2.1 的随机候选由本三角剖分中的 RNG 生成。不改线程或进程的全局种子。
        if (random_seed) m_dt.rng=CGAL::Random(*random_seed);
        if (relevance!=1.) {
            set_relevance(relevance);
            // 原生 setter 只更新系数；按新系数重新分类初始的边代价与传输计划。
            init_cost();
        }
    }

    auto simplify(std::size_t target, std::size_t limit, double tolerance)
    {
        // 与上游 run_under_wasserstein_tolerance 使用同一候选过滤和折叠过程。
        m_tolerance = tolerance;
        std::size_t n=0;
        while (number_of_vertices()>target && n<limit) {
            if (!decimate()) return std::make_pair(n,"no_feasible_collapse");
            ++n;
        }
        return std::make_pair(n,number_of_vertices()<=target?"target_reached":"collapse_budget");
    }
};

struct Sample { double mass; int first_row; };

auto reconstruct(Eigen::Ref<const compas::RowMatrixXd> points, Eigen::Ref<const Eigen::VectorXd> masses,
                 std::optional<int> target, std::optional<int> budget, std::optional<double> tolerance,
                 int relocation,int sample_size,bool use_flip,double relevance,
                 int global_relocation,std::optional<unsigned> random_seed)
{
    const auto limit=(std::numeric_limits<int>::max)();
    if (points.cols()!=2 || points.rows()<2 || points.rows()>limit/8
        || points.rows()!=masses.rows() || !points.allFinite() || !masses.allFinite()
        || (masses.array()<=0.).any())
        throw std::invalid_argument("Expected finite (N,2) points with finite positive sample masses");
    if ((!target && !budget && !tolerance) || (target && *target<1) || (budget && *budget<0)
        || (tolerance && (!std::isfinite(*tolerance) || *tolerance<0.)) || relocation<0 || relocation>10)
        throw std::invalid_argument("Invalid transport tolerance, vertex target, collapse budget or relocation count");
    if (sample_size<0 || sample_size>10000 || (random_seed && sample_size==0)
        || !std::isfinite(relevance) || relevance<1.e-12 || relevance>1.e12
        || global_relocation<0 || global_relocation>10)
        throw std::invalid_argument("Invalid transport sample size, random seed, relevance or global relocation count");

    const double x=std::midpoint(points.col(0).minCoeff(),points.col(0).maxCoeff());
    const double y=std::midpoint(points.col(1).minCoeff(),points.col(1).maxCoeff());
    const compas::RowMatrixXd local = points.rowwise()-Eigen::RowVector2d(x,y);
    const double scale = local.cwiseAbs().maxCoeff(), mass_scale=masses.maxCoeff();
    if (!(scale>0. && std::isfinite(scale)))
        throw std::invalid_argument("At least two distinct representable points are required");
    const double dist=tolerance?*tolerance/scale:-1.;
    if (tolerance && (!std::isfinite(dist) || (*tolerance>0. && !std::isnormal(dist))))
        throw std::invalid_argument("Transport tolerance is not representable relative to the sample scale");

    // 重合点的质量累加，避免 OTR 顶点映射覆盖同坐标的输入点。
    std::map<P,Sample,K::Less_xy_2> merged;
    for (int i=0;i<points.rows();++i) {
        const P p(local(i,0)/scale,local(i,1)/scale);
        const double m=masses(i)/mass_scale;
        if (!std::isnormal(m))
            throw std::invalid_argument("Sample mass ratio is not representable");
        const auto [it,inserted]=merged.emplace(p,Sample{m,i});
        if (!inserted) {
            if (!(points.row(i).array()==points.row(it->second.first_row).array()).all())
                throw std::invalid_argument("Distinct samples collapse at the normalization scale");
            it->second.mass+=m;
        }
    }
    if (merged.size()<2)
        throw std::invalid_argument("At least two distinct representable points are required");
    std::vector<std::pair<P,double>> data;
    data.reserve(merged.size());
    for (const auto& q : merged) data.emplace_back(q.first,q.second.mass);
    Bounded_otr otr(data,static_cast<unsigned>(relocation),static_cast<unsigned>(sample_size),
                    use_flip,relevance,random_seed);
    const std::size_t goal=static_cast<std::size_t>(target.value_or(1));
    const auto [steps,why]=otr.simplify(goal,budget?static_cast<std::size_t>(*budget):merged.size()-1,dist);
    // 这是单独的全图拟合，不改变 decimate 的次数，也不宣称仍满足前面的折叠容差。
    for (int i=0;i<global_relocation;++i) otr.relocate_all_points();
    std::vector<P> isolated;
    std::vector<K::Segment_2> segments;
    otr.list_output(std::back_inserter(isolated),std::back_inserter(segments));
    if (isolated.empty() && segments.empty())
        throw std::runtime_error("CGAL transportation reconstruction returned empty geometry");

    std::map<P,int,K::Less_xy_2> ids;
    for (const auto& e:segments) {
        if (e.is_degenerate()) throw std::runtime_error("CGAL produced a degenerate transport edge");
        ids.try_emplace(e.source(),-1);
        ids.try_emplace(e.target(),-1);
    }
    std::set<P,K::Less_xy_2> isolated_set;
    for (const auto& p:isolated) {
        if (!ids.try_emplace(p,-1).second)
            throw std::runtime_error("CGAL transport output contains duplicate or non-isolated isolated vertices");
        isolated_set.insert(p);
    }

    compas::RowMatrixXd vertices(ids.size(),2);
    compas::RowMatrixXi edges(segments.size(),2);
    Eigen::VectorXi iso(isolated.size()), source(ids.size());
    std::set<P,K::Less_xy_2> output;
    int i=0,j=0;
    for (auto& [p,id] : ids) {
        const auto original=merged.find(p);
        id=i;
        if (original==merged.end()) {
            vertices.row(i) << std::fma(scale,p.x(),x),std::fma(scale,p.y(),y);
            source(i)=-1;
        } else {
            vertices.row(i)=points.row(original->second.first_row);
            source(i)=original->second.first_row;
        }
        if (!vertices.row(i).allFinite()
            || !output.emplace(vertices(i,0),vertices(i,1)).second)
            throw std::runtime_error("CGAL transport vertices are not distinct finite float64 coordinates");
        if (isolated_set.contains(p)) iso(j++)=i;
        ++i;
    }
    std::set<std::pair<int,int>> links;
    for (const auto& e:segments) {
        const int a=ids.at(e.source()), b=ids.at(e.target());
        if (!links.emplace((std::min)(a,b),(std::max)(a,b)).second)
            throw std::runtime_error("CGAL transport output contains repeated edges");
    }
    i=0;
    for (auto [a,b]:links) edges.row(i++) << a,b;
    return std::make_tuple(std::move(vertices),std::move(edges),std::move(iso),std::move(source),
                           steps,otr.number_of_vertices(),std::string(why));
}
}

NB_MODULE(_transport_reconstruction_2,m)
{
    m.def("reconstruct",&reconstruct,"points"_a,"masses"_a,"target"_a,"budget"_a,"tolerance"_a,
          "relocation"_a,"sample_size"_a=0,"use_flip"_a=true,"relevance"_a=1.,
          "global_relocation"_a=0,"random_seed"_a=nb::none());
}
