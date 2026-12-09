// 二维自然邻域坐标：复用 Delaunay 索引，以精确权重求和归一化。
#include "compas.h"

#include <CGAL/Delaunay_triangulation_2.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Triangulation_vertex_base_with_info_2.h>
#include <CGAL/function_objects.h>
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
};
} // namespace

NB_MODULE(_interpolation_2, m)
{
    namespace nb = nanobind;
    using namespace nb::literals;
    nb::class_<NaturalNeighbor2>(m, "NaturalNeighbor2")
        .def(nb::init<Points>(), "sites"_a)
        .def("get_weights", &NaturalNeighbor2::weights, "queries"_a);
}
