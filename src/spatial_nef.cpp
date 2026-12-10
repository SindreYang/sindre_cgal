// CGAL Nef_3：有界或无界空间集合，保留开闭边界与低维分划标记。
#include "compas.h"
#include <nanobind/stl/pair.h>
#include <CGAL/Exact_integer.h>
#include <CGAL/Exact_rational.h>
#include <CGAL/Extended_homogeneous.h>
#include <CGAL/Fraction_traits.h>
#include <CGAL/Nef_polyhedron_3.h>
#include <array>
#include <cmath>
#include <stdexcept>

namespace {
using Z=CGAL::Exact_integer;
using Q=CGAL::Exact_rational;
using Kernel=CGAL::Extended_homogeneous<Z>;
using Nef=CGAL::Nef_polyhedron_3<Kernel>;
using Matrix=compas::RowMatrixXd;

template<std::size_t N>
auto homogeneous(const std::array<double,N>& coordinates)
{
    std::array<Z,N> numerators, denominators;
    Z common(1);
    CGAL::Fraction_traits<Q>::Decompose decompose;
    for (std::size_t i=0;i<N;++i) {
        if (!std::isfinite(coordinates[i]))
            throw std::invalid_argument("Nef coefficients and points must be finite");
        decompose(Q(coordinates[i]),numerators[i],denominators[i]);
        // float64 精确有理表示的约分分母是二的幂，最大者为公分母。
        if (denominators[i]>common) common=denominators[i];
    }
    for (std::size_t i=0;i<N;++i)
        numerators[i]*=common/denominators[i];
    return std::make_pair(std::move(numerators),std::move(common));
}

class Spatial_nef
{
    Nef nef_;

public:
    explicit Spatial_nef(const Nef& nef) : nef_(nef) {}

    static Spatial_nef space(bool complete) {
        return Spatial_nef(Nef(complete?Nef::COMPLETE:Nef::EMPTY));
    }

    static Spatial_nef halfspace(double a,double b,double c,double d,bool closed)
    {
        if (a==0. && b==0. && c==0.)
            throw std::invalid_argument("A Nef halfspace needs a nonzero plane normal");
        const auto [q,den]=homogeneous(std::array{-a,-b,-c,-d});
        // CGAL 构造负侧；这里返回与二维 Nef 接口一致的正侧。
        return Spatial_nef(Nef(Kernel::Plane_3(q[0],q[1],q[2],q[3]),closed?Nef::INCLUDED:Nef::EXCLUDED));
    }

    auto locate(Eigen::Ref<const Matrix> points) const
    {
        if (points.cols()!=3 || !points.allFinite())
            throw std::invalid_argument("Expected finite (N,3) Nef query points");
        Eigen::VectorXi marks(points.rows()), dimension(points.rows());
        for (Eigen::Index i=0;i<points.rows();++i) {
            const auto [q,den]=homogeneous(std::array{points(i,0),points(i,1),points(i,2)});
            const auto obj=nef_.locate(Kernel::Point_3(q[0],q[1],q[2],den));
            Nef::Vertex_const_handle v;
            Nef::Halfedge_const_handle e;
            Nef::Halffacet_const_handle f;
            Nef::Volume_const_handle volume;
            // 固定版 Nef_3 的 contains(Object_handle) 未实现，读取原生 SNC 标记。
            if (CGAL::assign(v,obj)) { marks(i)=v->mark(); dimension(i)=0; }
            else if (CGAL::assign(e,obj)) { marks(i)=e->mark(); dimension(i)=1; }
            else if (CGAL::assign(f,obj)) { marks(i)=f->mark(); dimension(i)=2; }
            else if (CGAL::assign(volume,obj)) { marks(i)=volume->mark(); dimension(i)=3; }
            else throw std::runtime_error("CGAL Nef point location returned no stratum");
        }
        return std::make_pair(std::move(marks),std::move(dimension));
    }

    Spatial_nef operation(const Spatial_nef& other,int mode) const
    {
        switch (mode) {
        case 0: return Spatial_nef(nef_*other.nef_);
        case 1: return Spatial_nef(nef_+other.nef_);
        case 2: return Spatial_nef(nef_-other.nef_);
        case 3: return Spatial_nef(nef_^other.nef_);
        default: throw std::invalid_argument("Unknown Nef binary operation");
        }
    }

    Spatial_nef transform(int mode) const
    {
        switch (mode) {
        case 0: return Spatial_nef(nef_.complement());
        case 1: return Spatial_nef(nef_.interior());
        case 2: return Spatial_nef(nef_.closure());
        case 3: return Spatial_nef(nef_.boundary());
        case 4: return Spatial_nef(nef_.regularization());
        default: throw std::invalid_argument("Unknown Nef topological operation");
        }
    }
};
}

NB_MODULE(_spatial_nef,m)
{
    nb::class_<Spatial_nef>(m,"SpatialNef")
        .def_static("space",&Spatial_nef::space)
        .def_static("halfspace",&Spatial_nef::halfspace)
        .def("locate",&Spatial_nef::locate)
        .def("operation",&Spatial_nef::operation)
        .def("transform",&Spatial_nef::transform);
}
