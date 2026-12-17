// 二维自然邻域坐标：复用 Delaunay 索引，以精确权重求和归一化。
#include "compas.h"
#include "neighbor_output_2.h"

#include <CGAL/Delaunay_triangulation_2.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Triangulation_vertex_base_with_info_2.h>
#include <CGAL/function_objects.h>
#include <CGAL/Interpolation_traits_2.h>
#include <CGAL/interpolation_functions.h>
#include <CGAL/natural_neighbor_coordinates_2.h>
#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {
using Kernel = CGAL::Exact_predicates_exact_constructions_kernel;
using Base = CGAL::Triangulation_vertex_base_with_info_2<int, Kernel>;
using Tds = CGAL::Triangulation_data_structure_2<Base>;
using Triangulation = CGAL::Delaunay_triangulation_2<Kernel, Tds>;
using Points = Eigen::Ref<const compas::RowMatrixXd>;
using RawWeight = std::pair<Triangulation::Vertex_handle, Kernel::FT>;

void check_coordinates(Points points)
{
    if (points.cols() != 2 || !points.allFinite() ||
        points.rows() >= (std::numeric_limits<int>::max)()) {
        throw std::invalid_argument("Expected finite Nx2 coordinates with 32-bit row indices");
    }
}

// 在构造时只建立一次站点三角剖分；各批次查询可复用。
class NaturalNeighbor2
{
    Triangulation dt_;
    std::vector<Triangulation::Vertex_handle> sites_;

    static bool on_hull(const Triangulation& dt,const Triangulation::Vertex_handle& h)
    {
        return dt.is_edge(h,dt.infinite_vertex());
    }

public:
    explicit NaturalNeighbor2(Points sites)
    {
        check_coordinates(sites);
        if (sites.rows() < 3) {
            throw std::invalid_argument("Expected at least three sites");
        }
        std::vector<std::pair<Kernel::Point_2, int>> positions;
        positions.reserve(sites.rows());
        for (Eigen::Index i = 0; i < sites.rows(); ++i) {
            positions.emplace_back(Kernel::Point_2(sites(i, 0), sites(i, 1)), static_cast<int>(i));
        }
        dt_.insert(positions.begin(), positions.end());
        if (dt_.number_of_vertices() != static_cast<std::size_t>(sites.rows())) {
            throw std::invalid_argument("Duplicate sites are not supported");
        }
        if (dt_.dimension() != 2) {
            throw std::invalid_argument("Sites must not be collinear");
        }
        sites_.resize(sites.rows());
        for (auto h:dt_.finite_vertex_handles()) sites_[h->info()]=h;
    }

    // 返回 CSR 偏移、原始站点索引和 float64 权重；凸包外的行为空。
    std::tuple<Eigen::VectorXi, Eigen::VectorXi, Eigen::VectorXd> weights(Points queries) const
    {
        check_coordinates(queries);
        Eigen::VectorXi offsets(queries.rows() + 1);
        offsets[0] = 0;
        std::vector<RawWeight> raw;
        std::vector<int> indices;
        std::vector<double> values;
        for (Eigen::Index i = 0; i < queries.rows(); ++i) {
            raw.clear();
            auto answer = CGAL::natural_neighbor_coordinates_2(
                dt_, Kernel::Point_2(queries(i, 0), queries(i, 1)),
                std::back_inserter(raw), CGAL::Identity<RawWeight>());
            if (answer.third) {
                if (raw.empty() || answer.second <= 0) {
                    throw std::runtime_error("Invalid natural neighbor normalization");
                }
                std::sort(raw.begin(), raw.end(), [](const auto& a, const auto& b) {
                    return a.first->info() < b.first->info();
                });
                const auto limit = static_cast<std::size_t>((std::numeric_limits<int>::max)());
                if (raw.size() > limit - indices.size()) {
                    throw std::overflow_error("Natural neighbor output exceeds the index limit");
                }
                for (const auto& entry : raw) {
                    const double weight = CGAL::to_double(entry.second / answer.second);
                    if (!std::isfinite(weight) || weight < 0.0 || weight > 1.0) {
                        throw std::runtime_error("Invalid natural neighbor weight");
                    }
                    indices.push_back(entry.first->info());
                    values.push_back(weight);
                }
            }
            offsets[i + 1] = static_cast<int>(indices.size());
        }
        Eigen::VectorXi out_indices = Eigen::Map<Eigen::VectorXi>(indices.data(), indices.size());
        Eigen::VectorXd out_values = Eigen::Map<Eigen::VectorXd>(values.data(), values.size());
        return {std::move(offsets), std::move(out_indices), std::move(out_values)};
    }
    // CGAL 用未舍入的自然邻域面积权重和站点梯度计算二次插值。
    Eigen::VectorXd quadratic(Points queries, Points values, Points gradients) const
    {
        check_coordinates(queries);
        const auto n = static_cast<Eigen::Index>(dt_.number_of_vertices());
        if (values.rows() != n || values.cols() != 1 || !values.allFinite() ||
            gradients.rows() != n || gradients.cols() != 2 || !gradients.allFinite()) {
            throw std::invalid_argument("Expected finite scalar values and Nx2 gradients matching the sites");
        }

        const auto value = [&](const Triangulation::Vertex_handle& v) {
            return std::make_pair(Kernel::FT(values(v->info(), 0)), true);
        };
        const auto gradient = [&](const Triangulation::Vertex_handle& v) {
            return std::make_pair(Kernel::Vector_2(gradients(v->info(), 0), gradients(v->info(), 1)), true);
        };
        const CGAL::Interpolation_traits_2<Kernel> traits;
        Eigen::VectorXd result = Eigen::VectorXd::Constant(
            queries.rows(), std::numeric_limits<double>::quiet_NaN());
        std::vector<RawWeight> raw;
        for (Eigen::Index i = 0; i < queries.rows(); ++i) {
            raw.clear();
            const Kernel::Point_2 p(queries(i, 0), queries(i, 1));
            const auto answer = CGAL::natural_neighbor_coordinates_2(
                dt_, p, std::back_inserter(raw), CGAL::Identity<RawWeight>());
            if (!answer.third) {
                continue;
            }
            if (raw.empty() || answer.second <= 0) {
                throw std::runtime_error("Invalid natural neighbor normalization");
            }
            const auto fitted = CGAL::quadratic_interpolation(
                raw.begin(), raw.end(), answer.second, p, value, gradient, traits);
            if (!fitted.second) {
                throw std::runtime_error("Natural neighbor quadratic interpolation failed");
            }
            result[i] = CGAL::to_double(fitted.first);
            if (!std::isfinite(result[i])) {
                throw std::overflow_error("Natural neighbor quadratic result exceeds float64 range");
            }
        }
        return result;
    }

    auto leave(Eigen::Ref<const Eigen::VectorXi> ids) const
    {
        neighbor_modes::CSR out(ids.size());
        for (Eigen::Index i=0;i<ids.size();++i) {
            if (ids[i]<0 || static_cast<std::size_t>(ids[i])>=sites_.size())
                throw std::invalid_argument("Native neighbor site index is out of range");
            const auto h=sites_[ids[i]];
            std::vector<std::pair<int,Kernel::FT>> values;
            if (!on_hull(dt_,h)) {
                std::vector<RawWeight> raw;
                const auto res=CGAL::natural_neighbor_coordinates_2(dt_,h,std::back_inserter(raw),
                                                                  CGAL::Identity<RawWeight>());
                if (res.third) for (const auto& [v,w]:raw) values.emplace_back(v->info(),w);
                out.append(i,values,res.second);
            } else out.append(i,values,Kernel::FT(0));
        }
        return out.finish();
    }

    compas::RowMatrixXd gradients(neighbor_modes::Values data) const
    {
        if (data.size()!=sites_.size() || !data.allFinite())
            throw std::invalid_argument("Expected finite scalar values on native neighbor sites");
        compas::RowMatrixXd out=compas::RowMatrixXd::Constant(data.size(),2,
                                    std::numeric_limits<double>::quiet_NaN());
        for (const auto& h:sites_) {
            if (on_hull(dt_,h)) continue;
            std::vector<RawWeight> raw;
            const auto res=CGAL::natural_neighbor_coordinates_2(dt_,h,std::back_inserter(raw),
                                                              CGAL::Identity<RawWeight>());
            if (!res.third) continue;
            std::map<Kernel::Point_2,Kernel::FT> samples;
            std::vector<neighbor_modes::Pair> entries;
            for (const auto& [v,w]:raw) if (w>0) {
                entries.emplace_back(v->point(),w);
                samples.emplace(v->point(),Kernel::FT(data[v->info()]));
            }
            const auto value=[&](const Kernel::Point_2& p){return std::make_pair(samples.at(p),true);};
            const auto result=neighbor_modes::gradient(entries,res.second,h->point(),
                                                   Kernel::FT(data[h->info()]),value);
            if (result) out.row(h->info())<<neighbor_modes::finite(result->x()),neighbor_modes::finite(result->y());
        }
        return out;
    }

    Eigen::VectorXd c1(Points queries,Points values,Points gradients,int kind) const
    {
        check_coordinates(queries);
        const auto n=static_cast<Eigen::Index>(sites_.size());
        if (kind<0 || kind>2 || values.rows()!=n || values.cols()!=1 || !values.allFinite() ||
            gradients.rows()!=n || gradients.cols()!=2 || !gradients.allFinite())
            throw std::invalid_argument("Expected finite scalar values and planar gradients matching the sites");
        const auto value=[&](const Triangulation::Vertex_handle& v) {
            return std::make_pair(Kernel::FT(values(v->info(),0)),true);
        };
        const auto grad=[&](const Triangulation::Vertex_handle& v) {
            return std::make_pair(Kernel::Vector_2(gradients(v->info(),0),gradients(v->info(),1)),true);
        };
        const CGAL::Interpolation_traits_2<Kernel> traits;
        Eigen::VectorXd out=Eigen::VectorXd::Constant(queries.rows(),std::numeric_limits<double>::quiet_NaN());
        std::vector<RawWeight> raw;
        for (Eigen::Index i=0;i<queries.rows();++i) {
            const Kernel::Point_2 p(queries(i,0),queries(i,1));
            raw.clear();
            const auto res=CGAL::natural_neighbor_coordinates_2(dt_,p,std::back_inserter(raw),
                                                              CGAL::Identity<RawWeight>());
            if (!res.third) continue;
            raw.erase(std::remove_if(raw.begin(),raw.end(),[](const auto& e){return e.second==0;}),raw.end());
            if (raw.empty() || res.second<=0) throw std::runtime_error("Invalid natural neighbor normalization");
            if (kind==2 && raw.size()==2) continue;  // Farin 原生只接受单站点或至少三个邻居。
            if (kind!=0) {
                const auto fitted=kind==1 ?
                    CGAL::sibson_c1_interpolation_square(raw.begin(),raw.end(),res.second,p,value,grad,traits) :
                    CGAL::farin_c1_interpolation(raw.begin(),raw.end(),res.second,p,value,grad,traits);
                if (!fitted.second) throw std::runtime_error("Native C1 interpolation failed");
                out[i]=neighbor_modes::finite(fitted.first);
                continue;
            }
            // 普通 Sibson 需要平方根；CGAL EPECK 的有理 FT 无精确根。
            // 邻域和归一化仍精确，明确用原生浮点 traits 执行距离组合。
            using F=compas::Kernel;
            std::vector<std::pair<F::Point_2,double>> converted;
            std::map<F::Point_2,int> ids;
            for (const auto& [v,w]:raw) {
                const F::Point_2 site(neighbor_modes::finite(v->point().x()),neighbor_modes::finite(v->point().y()));
                if (!ids.emplace(site,v->info()).second)
                    throw std::overflow_error("Native C1 sites coincide in float64");
                const double weight=neighbor_modes::finite(w/res.second);
                if (weight==0) throw std::overflow_error("Native C1 weight collapses in float64");
                converted.emplace_back(site,weight);
            }
            const auto vf=[&](const F::Point_2& q){return std::make_pair(values(ids.at(q),0),true);};
            const auto gf=[&](const F::Point_2& q){
                const int j=ids.at(q);
                return std::make_pair(F::Vector_2(gradients(j,0),gradients(j,1)),true);
            };
            const auto fitted=CGAL::sibson_c1_interpolation(converted.begin(),converted.end(),1.0,
                F::Point_2(queries(i,0),queries(i,1)),vf,gf,CGAL::Interpolation_traits_2<F>());
            if (!fitted.second || !std::isfinite(fitted.first))
                throw std::runtime_error("Invalid native floating Sibson C1 result");
            out[i]=fitted.first;
        }
        return out;
    }

};

Eigen::Vector2d gradient_at(Points query,double query_value,Points neighbors,
                           neighbor_modes::Values weights,neighbor_modes::Values values)
{
    check_coordinates(query);check_coordinates(neighbors);
    if (query.rows()!=1 || neighbors.rows()!=values.rows() || values.rows()!=weights.rows() ||
        !std::isfinite(query_value) || !weights.allFinite() || !values.allFinite() ||
        (weights.array()<0).any())
        throw std::invalid_argument("Expected one finite query and matching nonnegative neighbor weights and values");
    const Kernel::Point_2 p(query(0,0),query(0,1));
    std::map<Kernel::Point_2,Kernel::FT> samples;
    std::vector<neighbor_modes::Pair> entries;
    Kernel::FT norm(0);
    for (Eigen::Index i=0;i<values.size();++i) if (weights[i]>0) {
        const Kernel::Point_2 q(neighbors(i,0),neighbors(i,1));
        if (!samples.emplace(q,Kernel::FT(values[i])).second || q==p)
            throw std::invalid_argument("Gradient neighbors must be distinct from each other and the query");
        const auto weight=Kernel::FT(weights[i]);
        entries.emplace_back(q,weight);
        norm+=weight;
    }
    const auto value=[&](const Kernel::Point_2& q){return std::make_pair(samples.at(q),true);};
    const auto result=neighbor_modes::gradient(entries,norm,p,Kernel::FT(query_value),value);
    if (!result) throw std::invalid_argument("Neighbor directions do not span the plane");
    return Eigen::Vector2d(neighbor_modes::finite(result->x()),neighbor_modes::finite(result->y()));
}
} // namespace

NB_MODULE(_interpolation_2, m)
{
    namespace nb = nanobind;
    using namespace nb::literals;
    nb::class_<NaturalNeighbor2>(m, "NaturalNeighbor2")
        .def(nb::init<Points>(), "sites"_a)
        .def("get_weights", &NaturalNeighbor2::weights, "queries"_a)
        .def("quadratic", &NaturalNeighbor2::quadratic, "queries"_a, "values"_a, "gradients"_a)
        .def("get_leave_site_weights",&NaturalNeighbor2::leave,"ids"_a)
        .def("fit_gradients",&NaturalNeighbor2::gradients,"values"_a)
        .def("c1",&NaturalNeighbor2::c1,"queries"_a,"values"_a,"gradients"_a,"kind"_a);
    m.def("fit_gradient",&gradient_at,"query"_a,"query_value"_a,"neighbors"_a,"weights"_a,"values"_a);
}
