// CGAL Jet 与 VCM 法线估计，沿用现有点坐标/法线成对返回契约。
#include "compas.h"
#include <CGAL/Default_diagonalize_traits.h>
#include <CGAL/Orthogonal_k_neighbor_search.h>
#include <CGAL/Search_traits_3.h>
#include <CGAL/Search_traits_adapter.h>
#include <CGAL/jet_estimate_normals.h>
#include <CGAL/mst_orient_normals.h>
#include <CGAL/property_map.h>
#include <CGAL/vcm_estimate_normals.h>
#include <CGAL/vcm_estimate_edges.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
#include <tuple>

namespace {
using compas::Point;
using compas::Vector;
using Matrix = compas::RowMatrixXd;
using Entry = std::pair<Point, Vector>;

// VCM 球的平面裁剪与矩计算需要在 double 的安全尺度内。
bool valid_radius(double r)
{
    return std::isfinite(r) && r >= 1e-30 && r <= 1e30;
}

using Covariance=std::array<double,6>;
using Diagonalize=CGAL::Default_diagonalize_traits<double,3>;

std::vector<Covariance> covariances(const std::vector<Point>& points,double offset,double convolution,int knn)
{
    if (!valid_radius(offset) || (convolution!=0. && !valid_radius(convolution))
        || knn<0 || std::size_t(knn)>points.size() || (knn>0 && convolution!=0.))
        throw std::invalid_argument("Invalid VCM radius or k-neighbor convolution");
    std::vector<Covariance> cov;
    CGAL::compute_vcm(points,cov,offset,convolution);
    if (cov.size()!=points.size())
        throw std::runtime_error("VCM covariance output length does not match input");
    if (knn>0) {
        // 6.2.1 的固定 k vcm_convolve 未初始化累加数组；组合原生矩与原生
        // 正交 k 邻居查询，使用零初始化的局部累加，不调用有缺陷的重载。
        using Record=std::pair<Point,std::size_t>;
        using Traits=CGAL::Search_traits_adapter<Record,CGAL::First_of_pair_property_map<Record>,
                                                  CGAL::Search_traits_3<compas::Kernel>>;
        using Search=CGAL::Orthogonal_k_neighbor_search<Traits>;
        std::vector<Record> rows;
        rows.reserve(points.size());
        for (std::size_t i=0;i<points.size();++i) rows.emplace_back(points[i],i);
        Search::Tree tree(rows.begin(),rows.end());
        tree.build();
        std::vector<Covariance> out(points.size(),Covariance{});
        for (std::size_t i=0;i<points.size();++i) {
            Search search(tree,points[i],static_cast<unsigned>(knn));
            for (const auto& candidate:search)
                for (int j=0;j<6;++j) out[i][j]+=cov[candidate.first.second][j];
        }
        cov.swap(out);
    }
    for (const auto& r:cov)
        if (!std::all_of(r.begin(),r.end(),[](double x){return std::isfinite(x);}))
            throw std::runtime_error("CGAL returned a non-finite VCM covariance");
    return cov;
}

Matrix get_covariance(Eigen::Ref<const Matrix> xyz,double offset,double radius,int knn)
{
    if (xyz.cols()!=3 || xyz.rows()<4 || xyz.rows()>(std::numeric_limits<int>::max)()
        || !xyz.allFinite() || xyz.cwiseAbs().maxCoeff()>1e30)
        throw std::invalid_argument("Expected finite Nx3 VCM samples (N>=4) within +/-1e30");
    std::vector<Point> points;
    std::set<Point> unique;
    points.reserve(xyz.rows());
    for (Eigen::Index i=0;i<xyz.rows();++i) {
        points.emplace_back(xyz(i,0),xyz(i,1),xyz(i,2));
        if (!unique.insert(points.back()).second) throw std::invalid_argument("VCM needs distinct points");
    }
    if (std::all_of(points.begin()+2,points.end(),[&](const Point& p) {
        return CGAL::collinear(points[0],points[1],p);
    })) throw std::invalid_argument("VCM needs non-collinear points");
    const auto cov=covariances(points,offset,radius,knn);
    Matrix out(cov.size(),6);
    for (std::size_t i=0;i<cov.size();++i)
        for (int j=0;j<6;++j) out(i,j)=cov[i][j];
    return out;
}

Eigen::VectorXi get_feature_edges(Eigen::Ref<const Matrix> covariance,double threshold)
{
    if (covariance.cols()!=6 || covariance.rows()>(std::numeric_limits<int>::max)()
        || !covariance.allFinite() || !std::isfinite(threshold) || threshold<0. || threshold>.5)
        throw std::invalid_argument("Expected finite Nx6 covariance and a threshold in [0,0.5]");
    Eigen::VectorXi result=Eigen::VectorXi::Zero(covariance.rows());
    for (Eigen::Index i=0;i<covariance.rows();++i) {
        const double scale=covariance.row(i).cwiseAbs().maxCoeff();
        if (scale==0.) continue;
        Covariance c;
        for (int j=0;j<6;++j) c[j]=covariance(i,j)/scale;
        if (!(c[0]+c[3]+c[5]>0.))
            throw std::invalid_argument("Nonzero covariance must have positive trace");
        result(i)=CGAL::vcm_is_on_feature_edge(c,threshold)?1:0;
    }
    return result;
}

std::tuple<Matrix, Matrix> estimate(Eigen::Ref<const Matrix> points, int neighbors,
                                   bool erase, bool vcm, double offset, double convolution,
                                   double neighbor_radius, int degree_fitting, int knn)
{
    const Eigen::Index n = points.rows();
    if (points.cols() != 3 || n < (vcm ? 4 : 6) || n > (std::numeric_limits<int>::max)() ||
        !points.allFinite() || points.cwiseAbs().maxCoeff() > (vcm ? 1e30 : 1e100)) {
        throw std::invalid_argument("Expected a finite Nx3 surface point cloud in a numerically safe range");
    }
    if (neighbors < (vcm ? 2 : 5)) {
        throw std::invalid_argument("Jet requires at least five neighbors; VCM orientation requires at least two");
    }
    if (vcm && (!valid_radius(offset) || (convolution != 0 && !valid_radius(convolution)))) {
        throw std::invalid_argument("Invalid VCM offset or convolution radius");
    }

    if (!std::isfinite(neighbor_radius) || neighbor_radius<0. || neighbor_radius>1e100
        || (neighbor_radius>0. && neighbor_radius*neighbor_radius==0.) || degree_fitting<1 || degree_fitting>4
        || knn<0 || knn>n || (knn>0 && (!vcm || convolution!=0.)) || (vcm && neighbor_radius!=0.))
        throw std::invalid_argument("Invalid Jet radius/degree or VCM k-neighbor count");
    if (!vcm) {
        const int required=(degree_fitting+1)*(degree_fitting+2)/2;
        if (n<required || (neighbor_radius==0. && neighbors+1LL<required))
            throw std::invalid_argument("Too few points for the chosen Jet degree");
    }

    std::vector<Entry> oriented;
    oriented.reserve(n);
    {
        std::set<Point> seen;
        for (Eigen::Index i = 0; i < n; ++i) {
            const Point p(points(i, 0), points(i, 1), points(i, 2));
            if (!seen.insert(p).second) {
                throw std::invalid_argument("Jet and VCM require distinct input points");
            }
            oriented.emplace_back(p, CGAL::NULL_VECTOR);
        }
    }

    const Point& a = oriented[0].first;
    const Point& b = oriented[1].first;
    const auto c = std::find_if(oriented.cbegin() + 2, oriented.cend(), [&](const Entry& e) {
        return !CGAL::collinear(a, b, e.first);
    });
    if (c == oriented.cend()) {
        throw std::invalid_argument("Jet and VCM require non-collinear points");
    }

    const unsigned k = static_cast<unsigned>(std::min<Eigen::Index>(neighbors, n - 1));
    const auto params = CGAL::parameters::point_map(CGAL::First_of_pair_property_map<Entry>())
        .normal_map(CGAL::Second_of_pair_property_map<Entry>());
    if (vcm && knn>0) {
        std::vector<Point> points;
        points.reserve(oriented.size());
        for (const auto& e:oriented) points.push_back(e.first);
        const auto cov=covariances(points,offset,0.,knn);
        for (std::size_t i=0;i<cov.size();++i) {
            std::array<double,3> nvec;
            if (!Diagonalize::extract_largest_eigenvector_of_covariance_matrix(cov[i],nvec))
                throw std::runtime_error("Cannot extract VCM normal from covariance");
            oriented[i].second=Vector(nvec[0],nvec[1],nvec[2]);
        }
    } else if (vcm) {
        CGAL::vcm_estimate_normals(oriented, offset, convolution, params);
    } else {
        CGAL::jet_estimate_normals<CGAL::Sequential_tag>(oriented, k,
            params.degree_fitting(static_cast<unsigned>(degree_fitting)).neighbor_radius(neighbor_radius));
    }
    for (auto& e : oriented) {
        const double norm_squared = e.second.squared_length();
        if (!std::isfinite(norm_squared) || norm_squared <= 0) {
            throw std::runtime_error("CGAL normal estimation produced a zero or non-finite normal");
        }
        e.second = e.second / std::sqrt(norm_squared);
    }

    // 与 PCA 路径一致：MST 可重排，点与其法线始终成对输出。
    if (const auto end = CGAL::mst_orient_normals(oriented, k, params); erase) {
        oriented.erase(end, oriented.end());
    }
    Matrix p(oriented.size(), 3), normals(oriented.size(), 3);
    for (Eigen::Index i = 0; i < static_cast<Eigen::Index>(oriented.size()); ++i) {
        const auto& [x,y] = oriented[i];
        p.row(i) << x.x(), x.y(), x.z();
        normals.row(i) << y.x(), y.y(), y.z();
    }
    return {std::move(p), std::move(normals)};
}
} // namespace

NB_MODULE(_advanced_normals, m)
{
    m.def("estimate", &estimate, "points"_a, "neighbors"_a, "erase"_a, "vcm"_a,
          "offset_radius"_a, "convolution_radius"_a, "neighbor_radius"_a=0., "degree_fitting"_a=2, "convolution_k"_a=0);
    m.def("covariance",&get_covariance,nb::call_guard<nb::gil_scoped_release>());
    m.def("feature_edges",&get_feature_edges,nb::call_guard<nb::gil_scoped_release>());
}
