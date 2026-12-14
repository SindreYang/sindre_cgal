// 精确 Nef 平面集合：集合运算保留开边界与低维部分。
#include "compas.h"
#include <CGAL/Simple_cartesian.h>
#include <CGAL/Exact_rational.h>
#include <CGAL/Extended_cartesian.h>
#include <CGAL/Nef_polyhedron_2.h>
#include <CGAL/Polygon_2.h>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {
using FT=CGAL::Exact_rational;
using K=CGAL::Simple_cartesian<FT>;
using Nef=CGAL::Nef_polyhedron_2<CGAL::Extended_cartesian<FT>>;
using P=Nef::Point;
using Rows=Eigen::Ref<const compas::RowMatrixXd>;

class PlanarNef {
    Nef data_;
    explicit PlanarNef(Nef n):data_(std::move(n)) {}
public:
    static PlanarNef polygon(Rows rows,bool closed)
    {
        if (rows.rows()<3 || rows.cols()!=2 || !rows.allFinite())
            throw std::invalid_argument("Expected finite Nx2 polygon vertices (N>=3)");
        std::vector<P> points;
        points.reserve(rows.rows());
        for (Eigen::Index i=0;i<rows.rows();++i) points.emplace_back(rows(i,0),rows(i,1));
        if (points.front()==points.back()) points.pop_back();
        // 精确验证简单环；接受两类绕序。
        if (points.size()<3) throw std::invalid_argument("A polygon needs at least 3 distinct points");
        CGAL::Polygon_2<K> poly(points.begin(),points.end());
        if (!poly.is_simple() || poly.orientation()==CGAL::COLLINEAR)
            throw std::invalid_argument("Expected a simple nondegenerate polygon");
        if (poly.orientation()==CGAL::CLOCKWISE)
            std::reverse(points.begin(),points.end());
        return PlanarNef(Nef(points.begin(),points.end(),closed?Nef::INCLUDED:Nef::EXCLUDED));
    }
    static PlanarNef halfplane(double a,double b,double c,bool closed)
    {
        if (!std::isfinite(a)||!std::isfinite(b)||!std::isfinite(c)||(a==0.&&b==0.))
            throw std::invalid_argument("Expected finite half-plane coefficients with nonzero normal");
        return PlanarNef(Nef(Nef::Line(FT(a),FT(b),FT(c)),closed?Nef::INCLUDED:Nef::EXCLUDED));
    }
    PlanarNef operation(const PlanarNef& right,int op) const
    {
        if(op==0) return PlanarNef(data_.intersection(right.data_));
        if(op==1) return PlanarNef(data_.join(right.data_));
        if(op==2) return PlanarNef(data_.difference(right.data_));
        if(op==3) return PlanarNef(data_.symmetric_difference(right.data_));
        throw std::invalid_argument("Unknown planar set operation");
    }
    PlanarNef transform(int op) const
    {
        if(op==0) return PlanarNef(data_.complement());
        if(op==1) return PlanarNef(data_.interior());
        if(op==2) return PlanarNef(data_.closure());
        if(op==3) return PlanarNef(data_.boundary());
        throw std::invalid_argument("Unknown planar set transformation");
    }
    bool is_empty() const { return data_.is_empty(); }
    bool is_plane() const { return data_.is_plane(); }
    Eigen::VectorXi contains(Rows rows) const
    {
        if (rows.cols()!=2 || !rows.allFinite())
            throw std::invalid_argument("Expected finite Nx2 query coordinates");
        Eigen::VectorXi out(rows.rows());
        for(Eigen::Index i=0;i<rows.rows();++i) {
            const auto object=data_.locate(P(rows(i,0),rows(i,1)));
            out(i)=data_.contains(object);
        }
        return out;
    }
};
}

NB_MODULE(_planar_nef,m)
{
    nb::class_<PlanarNef>(m,"PlanarNef")
        .def_static("polygon",&PlanarNef::polygon)
        .def_static("halfplane",&PlanarNef::halfplane)
        .def("operation",&PlanarNef::operation)
        .def("transform",&PlanarNef::transform)
        .def("is_empty",&PlanarNef::is_empty)
        .def("is_plane",&PlanarNef::is_plane)
        .def("contains",&PlanarNef::contains);
}
