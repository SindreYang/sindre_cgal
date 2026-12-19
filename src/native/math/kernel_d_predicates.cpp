// CGAL Kernel_d 的精确高维线性几何谓词。
// 坐标先按原 float64 的精确有理数构造，结果不重新进行浮点舍入。
#include "compas.h"
#include <CGAL/Cartesian_d.h>
#include <CGAL/Exact_rational.h>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Kernel = CGAL::Cartesian_d<CGAL::Exact_rational>;
using Point = Kernel::Point_d;
using Rows = Eigen::Ref<const compas::RowMatrixXd>;
using Result = Eigen::VectorXi;
constexpr int lo_dim=4, hi_dim=64;
constexpr int max_id=(std::numeric_limits<int>::max)();

void check_packed(Rows data,int n,int d)
{
    if (d<lo_dim || d>hi_dim || n<0 || n>max_id/(d+1)
        || data.cols()!=static_cast<Eigen::Index>(n)*d || data.rows()>max_id || !data.allFinite())
        throw std::invalid_argument("Expected finite high-dimensional point batches within matrix capacity");
}

Point point(const double* row,int d)
{
    return Point(d,row,row+d);
}

void unpack(const double* row,int n,int d,std::vector<Point>& out)
{
    out.clear();
    for (int i=0;i<n;++i) out.push_back(point(row+static_cast<Eigen::Index>(i)*d,d));
}

Result rank(Rows batches,int n,int d)
{
    check_packed(batches,n,d);
    if (!n) return Result::Constant(batches.rows(),-1);
    const auto predicate=Kernel().affine_rank_d_object();
    Result out(batches.rows());
    std::vector<Point> points;
    points.reserve(n);
    for (Eigen::Index i=0;i<batches.rows();++i) {
        unpack(batches.row(i).data(),n,d,points);
        out(i)=predicate(points.begin(),points.end());
    }
    return out;
}

Result orientation(Rows batches,int d)
{
    if (d<lo_dim || d>hi_dim)
        throw std::invalid_argument("Expected dimension in [4,64]");
    check_packed(batches,d+1,d);
    const auto predicate=Kernel().orientation_d_object();
    Result out(batches.rows());
    std::vector<Point> points;
    points.reserve(d+1);
    for (Eigen::Index i=0;i<batches.rows();++i) {
        unpack(batches.row(i).data(),d+1,d,points);
        out(i)=static_cast<int>(predicate(points.begin(),points.end()));
    }
    return out;
}

Result simplex_query(Rows batches,Rows query,int n,bool sphere)
{
    if (query.cols()<lo_dim || query.cols()>hi_dim || query.rows()!=batches.rows() || !query.allFinite())
        throw std::invalid_argument("Expected one finite query point per high-dimensional simplex");
    const int d=static_cast<int>(query.cols());
    check_packed(batches,n,d);
    if (n<1 || n>d+1 || (sphere && n!=d+1))
        throw std::invalid_argument("Invalid simplex vertex count");

    const auto affine_rank=Kernel().affine_rank_d_object();
    const auto inside=Kernel().contained_in_simplex_d_object();
    const auto sphere_side=Kernel().side_of_bounded_sphere_d_object();
    Result out(batches.rows());
    std::vector<Point> points;
    points.reserve(n);
    for (Eigen::Index i=0;i<batches.rows();++i) {
        unpack(batches.row(i).data(),n,d,points);
        if (affine_rank(points.begin(),points.end())!=n-1)
            throw std::invalid_argument("Affinely dependent simplex at batch row "+std::to_string(i));
        const Point q=point(query.row(i).data(),d);
        if (sphere) out(i)=static_cast<int>(sphere_side(points.begin(),points.end(),q));
        else out(i)=inside(points.begin(),points.end(),q)?1:0;
    }
    return out;
}

Result compare_distances(Rows center,Rows a,Rows b)
{
    if (center.cols()<lo_dim || center.cols()>hi_dim || center.cols()!=a.cols() || center.cols()!=b.cols()
        || center.rows()!=a.rows() || center.rows()!=b.rows() || center.rows()>max_id
        || !center.allFinite() || !a.allFinite() || !b.allFinite())
        throw std::invalid_argument("Expected matching finite high-dimensional coordinate rows");
    const int d=static_cast<int>(center.cols());
    const auto distance=Kernel().squared_distance_d_object();
    Result out(center.rows());
    for (Eigen::Index i=0;i<center.rows();++i) {
        const Point p=point(center.row(i).data(),d);
        const auto l=distance(p,point(a.row(i).data(),d));
        const auto r=distance(p,point(b.row(i).data(),d));
        out(i)=static_cast<int>(CGAL::compare(l,r));
    }
    return out;
}
}

NB_MODULE(_kernel_d_predicates,m)
{
    m.def("affine_rank",&rank,nb::call_guard<nb::gil_scoped_release>());
    m.def("orientation",&orientation,nb::call_guard<nb::gil_scoped_release>());
    m.def("simplex_query",&simplex_query,nb::call_guard<nb::gil_scoped_release>());
    m.def("compare_distances",&compare_distances,nb::call_guard<nb::gil_scoped_release>());
}
