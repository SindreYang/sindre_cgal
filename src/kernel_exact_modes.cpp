// 二维/三维定向圆球谓词与二维原生有理旋转。
#include "compas.h"
#include <CGAL/Aff_transformation_2.h>
#include <CGAL/Cartesian.h>
#include <CGAL/Exact_rational.h>
#include <CGAL/Kernel/global_functions.h>
#include <array>
#include <cmath>
#include <sstream>
#include <vector>
#include <nanobind/stl/vector.h>

namespace {
using K=compas::Kernel;
using D=compas::RowMatrixXd;
using A=Eigen::Ref<const D>;

Eigen::VectorXi oriented_circumball(A simplex,A queries)
{
    const auto d=simplex.cols();
    if ((d!=2 && d!=3) || simplex.rows()!=d+1 || queries.cols()!=d ||
        !simplex.allFinite() || !queries.allFinite())
        throw std::invalid_argument("Expected matching oriented triangle or tetrahedron and query points");
    Eigen::VectorXi result(queries.rows());
    if (d==2) {
        const auto point=[](A a,Eigen::Index i){return K::Point_2(a(i,0),a(i,1));};
        const auto p=point(simplex,0),q=point(simplex,1),r=point(simplex,2);
        if (CGAL::collinear(p,q,r)) throw std::invalid_argument("Circle needs non-collinear sites");
        for (Eigen::Index i=0;i<queries.rows();++i)
            result(i)=CGAL::side_of_oriented_circle(p,q,r,point(queries,i));
    } else {
        const auto point=[](A a,Eigen::Index i){return K::Point_3(a(i,0),a(i,1),a(i,2));};
        const auto p=point(simplex,0),q=point(simplex,1),r=point(simplex,2),s=point(simplex,3);
        if (CGAL::coplanar(p,q,r,s)) throw std::invalid_argument("Sphere needs non-coplanar sites");
        for (Eigen::Index i=0;i<queries.rows();++i)
            result(i)=CGAL::side_of_oriented_sphere(p,q,r,s,point(queries,i));
    }
    return result;
}

auto rational_rotation(double x,double y,double epsilon)
{
    using FT=CGAL::Exact_rational;
    using Q=CGAL::Cartesian<FT>;
    if (!std::isfinite(x) || !std::isfinite(y) || (x==0. && y==0.) ||
        !std::isfinite(epsilon) || epsilon<1e-14 || epsilon>=1.)
        throw std::invalid_argument("Expected nonzero rotation direction and epsilon in [1e-14,1)");
    const Q::Direction_2 dir{FT(x),FT(y)};
    const Q::Aff_transformation_2 rotation(CGAL::ROTATION,dir,FT(epsilon));
    Eigen::Matrix2d out;
    std::vector<std::string> fractions;
    for (int i=0;i<2;++i) for (int j=0;j<2;++j) {
        const auto c=rotation.cartesian(i,j);
        out(i,j)=CGAL::to_double(c);
        std::ostringstream stream;
        stream<<c;
        fractions.push_back(stream.str());
    }
    return std::make_tuple(out,std::move(fractions));
}
} // namespace

NB_MODULE(_kernel_exact_modes,m)
{
    m.def("oriented_circumball",&oriented_circumball);
    m.def("rational_rotation",&rational_rotation);
}
