// 6.2.1 通用维数核构造和查询。内部保留精确有理数，数组边界显式转回浮点。
#include "compas.h"
#include <CGAL/Cartesian_d.h>
#include <CGAL/Exact_rational.h>
#include <CGAL/intersections_d.h>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <type_traits>
#include <variant>

namespace {
using R=CGAL::Exact_rational;
using K=CGAL::Cartesian_d<R>;
using P=K::Point_d;
using L=K::Line_d;
using S=K::Segment_d;
using Y=K::Ray_d;
using H=K::Hyperplane_d;
using D=compas::RowMatrixXd;
using A=Eigen::Ref<const D>;
using Primitive=std::variant<L,Y,S,H>;
using Output=std::pair<int,D>;

class Coordinates {
public:
    static void check(A rows)
    {
        if (rows.cols()<1 || rows.cols()>64 || rows.rows()>100000 || !rows.allFinite() ||
            (rows.cwiseAbs().array()>1e140).any())
            throw std::invalid_argument("Expected representable finite coordinates in 1..64 dimensions");
    }
    static P point(A rows,Eigen::Index i)
    {
        std::vector<R> xs;
        xs.reserve(rows.cols());
        for (Eigen::Index j=0;j<rows.cols();++j) xs.emplace_back(rows(i,j));
        return P(static_cast<int>(xs.size()),xs.begin(),xs.end());
    }
    static Eigen::RowVectorXd row(const P& p)
    {
        Eigen::RowVectorXd dst(p.dimension());
        for (int j=0;j<p.dimension();++j) dst(j)=CGAL::to_double(p.cartesian(j));
        if (!dst.allFinite()) throw std::runtime_error("Exact coordinates cannot be exported as float64");
        return dst;
    }
    static std::vector<P> simplex(A rows)
    {
        check(rows);
        if (rows.rows()!=rows.cols()+1)
            throw std::invalid_argument("Circumsphere requires d+1 points in dimension d");
        std::vector<P> points;
        points.reserve(rows.rows());
        for (Eigen::Index i=0;i<rows.rows();++i) points.push_back(point(rows,i));
        if (!K{}.affinely_independent_d_object()(points.begin(),points.end()))
            throw std::invalid_argument("Circumsphere points must be affinely independent");
        return points;
    }
    static H hyperplane(A coeff)
    {
        if (!coeff.allFinite() || coeff.rows()!=1 || coeff.cols()<2 || coeff.cols()>65 ||
            (coeff.leftCols(coeff.cols()-1).array()==0).all())
            throw std::invalid_argument("A hyperplane needs d+1 finite coefficients and a nonzero normal");
        std::vector<R> xs;
        xs.reserve(coeff.cols());
        for (Eigen::Index j=0;j<coeff.cols();++j) xs.emplace_back(coeff(0,j));
        return H(static_cast<int>(xs.size()-1),xs.begin(),xs.end());
    }
    static Primitive primitive(A a,int mode)
    {
        if (mode==3) return hyperplane(a);
        check(a);
        if (a.rows()!=2 || mode<0 || mode>2)
            throw std::invalid_argument("Expected two distinct points defining a line, ray or segment");
        const auto p=point(a,0),q=point(a,1);
        if (p==q) throw std::invalid_argument("Linear primitive endpoints must be distinct");
        if (mode==0) return L(p,q);
        if (mode==1) return Y(p,q);
        return S(p,q);
    }
    static void pair(A a,A b)
    {
        check(a);check(b);
        if (a.rows()!=b.rows() || a.cols()!=b.cols())
            throw std::invalid_argument("Expected matching point coordinate arrays");
    }
};

Eigen::VectorXi compare_lex(A a,A b)
{
    Coordinates::pair(a,b);
    const auto compare=K{}.compare_lexicographically_d_object();
    Eigen::VectorXi out(a.rows());
    for (Eigen::Index i=0;i<a.rows();++i)
        out(i)=compare(Coordinates::point(a,i),Coordinates::point(b,i));
    return out;
}

Eigen::VectorXd squared_distance(A a,A b)
{
    Coordinates::pair(a,b);
    const auto distance=K{}.squared_distance_d_object();
    Eigen::VectorXd out(a.rows());
    for (Eigen::Index i=0;i<a.rows();++i)
        out(i)=CGAL::to_double(distance(Coordinates::point(a,i),Coordinates::point(b,i)));
    if (!out.allFinite()) throw std::runtime_error("Squared distance cannot be exported");
    return out;
}

Eigen::VectorXi oriented_side(A simplex,A queries)
{
    const auto p=Coordinates::simplex(simplex);
    Coordinates::check(queries);
    if (queries.cols()!=simplex.cols())
        throw std::invalid_argument("Point dimension does not match the defining simplex");
    const auto side=K{}.side_of_oriented_sphere_d_object();
    Eigen::VectorXi out(queries.rows());
    for (Eigen::Index i=0;i<queries.rows();++i)
        out(i)=side(p.begin(),p.end(),Coordinates::point(queries,i));
    return out;
}

Eigen::RowVectorXd sphere_center(A rows)
{
    const auto p=Coordinates::simplex(rows);
    return Coordinates::row(K{}.center_of_sphere_d_object()(p.begin(),p.end()));
}

Eigen::VectorXi plane_side(A coeff,A queries)
{
    const H h=Coordinates::hyperplane(coeff);
    Coordinates::check(queries);
    if (queries.cols()!=h.dimension())
        throw std::invalid_argument("Point dimension does not match the hyperplane");
    Eigen::VectorXi out(queries.rows());
    for (Eigen::Index i=0;i<queries.rows();++i) out(i)=h.oriented_side(Coordinates::point(queries,i));
    return out;
}

D affine(A input,A matrix)
{
    Coordinates::check(input);
    const auto d=static_cast<int>(input.cols());
    if (matrix.rows()!=d+1 || matrix.cols()!=d+1 || !matrix.allFinite() ||
        !(matrix.row(d).head(d).array()==0).all() || matrix(d,d)!=1.)
        throw std::invalid_argument("An affine matrix must have d+1 rows and last row (0,...,0,1)");
    K::LA::Matrix m(d+1,d+1);
    for (int i=0;i<=d;++i) for (int j=0;j<=d;++j) m(i,j)=R(matrix(i,j));
    const K::Aff_transformation_d transform(m);
    D out(input.rows(),d);
    for (Eigen::Index i=0;i<input.rows();++i) out.row(i)=Coordinates::row(Coordinates::point(input,i).transform(transform));
    return out;
}

template<typename Geometry>
Output decode(const Geometry& x)
{
    if constexpr (std::is_same_v<Geometry,P>) {
        return {0,D(Coordinates::row(x))};
    } else {
        D out(2,x.dimension());
        if constexpr (std::is_same_v<Geometry,S>) {
            out.row(0)=Coordinates::row(x.source());
            out.row(1)=Coordinates::row(x.target());
            return {3,std::move(out)};
        } else {
            out.row(0)=Coordinates::row(x.point(0));
            out.row(1)=Coordinates::row(x.point(1));
            return {std::is_same_v<Geometry,L>?1:2,std::move(out)};
        }
    }
}

template<class T>
auto with_pair(A a,int a_mode,A b,int b_mode,T eval)
{
    const auto lhs=Coordinates::primitive(a,a_mode),rhs=Coordinates::primitive(b,b_mode);
    const auto da=a.cols()-(a_mode==3);
    if (da!=b.cols()-(b_mode==3))
        throw std::invalid_argument("Intersection input dimensions differ");
    return std::visit([&](const auto& x,const auto& y) -> decltype(eval(L{},Y{},da)) {
        using X=std::decay_t<decltype(x)>;
        using Y2=std::decay_t<decltype(y)>;
        if constexpr (std::is_same_v<X,H> && std::is_same_v<Y2,H>)
            throw std::invalid_argument("Two hyperplanes are not supported as an intersection pair");
        else if constexpr (std::is_same_v<X,H>)
            return eval(y,x,da);
        else
            return eval(x,y,da);
    },lhs,rhs);
}

bool intersects(A a,int a_mode,A b,int b_mode)
{
    return with_pair(a,a_mode,b,b_mode,[](const auto& x,const auto& y,Eigen::Index) {
        return CGAL::do_intersect(x,y);
    });
}

Output intersection(A a,int a_mode,A b,int b_mode)
{
    return with_pair(a,a_mode,b,b_mode,[](const auto& x,const auto& y,Eigen::Index dims) -> Output {
        auto hit=CGAL::intersection(x,y);
        return hit?std::visit([](const auto& value){return decode(value);},*hit):Output{-1,D(0,dims)};
    });
}
} // namespace

NB_MODULE(_kernel_d_constructions,m)
{
    m.def("compare_lex",&compare_lex);
    m.def("squared_distance",&squared_distance);
    m.def("oriented_side",&oriented_side);
    m.def("sphere_center",&sphere_center);
    m.def("plane_side",&plane_side);
    m.def("affine",&affine);
    m.def("intersects",&intersects);
    m.def("intersection",&intersection);
}
