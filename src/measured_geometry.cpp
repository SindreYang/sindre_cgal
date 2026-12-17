// 按指定图元测度调用 CGAL 拟合与质心，不将顶点平均用作面积/体积代替。
#include "compas.h"
#include <CGAL/barycenter.h>
#include <CGAL/centroid.h>
#include <CGAL/linear_least_squares_fitting_3.h>
#include <cmath>
#include <stdexcept>
#include <variant>

namespace {
using K=compas::Kernel;
using P=K::Point_3;
using V=Eigen::Vector3d;
using A=Eigen::Ref<const compas::RowMatrixXd>;
using Sources=std::variant<std::vector<P>,std::vector<K::Segment_3>,
                           std::vector<K::Triangle_3>,std::vector<K::Tetrahedron_3>>;
using Fit=std::tuple<V,V,double>;

P point(A a,Eigen::Index i,int offset=0)
{
    return {a(i,offset),a(i,offset+1),a(i,offset+2)};
}

V vec(const K::Vector_3& v) { return {v.x(),v.y(),v.z()}; }
V vec(const P& p) { return {p.x(),p.y(),p.z()}; }

template<int kind>
auto build(A a)
{
    using G=std::conditional_t<kind==0,P,std::conditional_t<kind==1,K::Segment_3,
                     std::conditional_t<kind==2,K::Triangle_3,K::Tetrahedron_3>>>;
    std::vector<G> out;
    out.reserve(a.rows());
    for (Eigen::Index i=0;i<a.rows();++i) {
        const auto p=point(a,i);
        if constexpr (kind==0) out.push_back(p);
        else if constexpr(kind==1) {
            const auto q=point(a,i,3);
            if (p==q) throw std::invalid_argument("Degenerate segment");
            out.emplace_back(p,q);
        } else {
            const auto q=point(a,i,3),r=point(a,i,6);
            if constexpr (kind==2) {
                if (CGAL::collinear(p,q,r)) throw std::invalid_argument("Degenerate triangle");
                out.emplace_back(p,q,r);
            } else {
                const auto s=point(a,i,9);
                if (CGAL::coplanar(p,q,r,s)) throw std::invalid_argument("Degenerate tetrahedron");
                out.emplace_back(p,q,r,s);
            }
        }
    }
    return out;
}

Sources geometry(A a,int kind)
{
    if (kind<0 || kind>3 || a.cols()!=3*(kind+1) || a.rows()==0 || a.rows()>100000 ||
        !a.allFinite() || (a.cwiseAbs().array()>1e30).any())
        throw std::invalid_argument("Expected nonempty finite 3D primitives of the selected kind");
    switch (kind) {
        case 0:return build<0>(a);
        case 1:return build<1>(a);
        case 2:return build<2>(a);
        default:return build<3>(a);
    }
}

template<class Range,class F>
auto with_measure(const Range& range,int measure,F f)
{
    using G=typename Range::value_type;
    if (measure==0) return f(range,CGAL::Dimension_tag<0>());
    if constexpr (!std::is_same_v<G,P>) {
        if (measure==1) return f(range,CGAL::Dimension_tag<1>());
        if constexpr (!std::is_same_v<G,K::Segment_3>) {
            if (measure==2) return f(range,CGAL::Dimension_tag<2>());
            if constexpr (std::is_same_v<G,K::Tetrahedron_3>) {
                if (measure==3) return f(range,CGAL::Dimension_tag<3>());
            }
        }
    }
    throw std::invalid_argument("Measure exceeds the dimension of the chosen primitive");
}

// 6.2.1 没有线段点测度和四面体低维质心重载；三角形线测度的
// 内部 push_back 也不匹配。展开对应图元后仍由原生质心执行积分。
// 以每个输入图元为单位保留顶点、边、面的重数。
template<class Range,int dim>
P primitive_centroid(const Range& range,CGAL::Dimension_tag<dim> tag)
{
    using G=typename Range::value_type;
    constexpr bool is_segment=std::is_same_v<G,K::Segment_3>;
    constexpr bool is_triangle=std::is_same_v<G,K::Triangle_3>;
    constexpr bool is_tet=std::is_same_v<G,K::Tetrahedron_3>;
    if constexpr (dim==0 && (is_segment || is_tet)) {
        std::vector<P> vertices;
        vertices.reserve((is_segment?2:4)*range.size());
        for (const auto& g:range) {
            if constexpr (is_segment) {
                vertices.push_back(g.source());
                vertices.push_back(g.target());
            } else {
                for (int i=0;i<4;++i) vertices.push_back(g.vertex(i));
            }
        }
        return CGAL::centroid(vertices.cbegin(),vertices.cend(),tag);
    } else if constexpr (dim==1 && (is_triangle || is_tet)) {
        constexpr int count=is_triangle?3:4;
        std::vector<K::Segment_3> edges;
        edges.reserve(count*(count-1)/2*range.size());
        for (const auto& g:range)
            for (int i=0;i<count;++i)
                for (int j=i+1;j<count;++j)
                    edges.emplace_back(g.vertex(i),g.vertex(j));
        return CGAL::centroid(edges.cbegin(),edges.cend(),tag);
    } else if constexpr (dim==2 && is_tet) {
        std::vector<K::Triangle_3> faces;
        faces.reserve(4*range.size());
        for (const auto& g:range)
            for (int i=0;i<4;++i)
                faces.emplace_back(g.vertex((i+1)%4),g.vertex((i+2)%4),g.vertex((i+3)%4));
        return CGAL::centroid(faces.cbegin(),faces.cend(),tag);
    } else {
        return CGAL::centroid(range.cbegin(),range.cend(),tag);
    }
}

V centroid(A rows,int kind,int measure)
{
    const auto input=geometry(rows,kind);
    return std::visit([&](const auto& range) {
        return with_measure(range,measure,[](const auto& r,const auto tag){
            auto p=vec(primitive_centroid(r,tag));
            if (!p.allFinite()) throw std::runtime_error("Centroid cannot be represented");
            return p;
        });
    },input);
}

Fit fit(A rows,int kind,int measure,bool plane)
{
    const auto input=geometry(rows,kind);
    if (kind==0 && rows.rows()<2)
        throw std::invalid_argument("Point fitting needs two or more sites");
    return std::visit([&](const auto& range) {
        return with_measure(range,measure,[&](const auto& r,const auto tag)->Fit {
            P anchor;
            double quality;
            V direction;
            if (plane) {
                K::Plane_3 fitted;
                quality=CGAL::linear_least_squares_fitting_3(r.cbegin(),r.cend(),fitted,anchor,tag);
                direction=vec(fitted.orthogonal_vector());
            } else {
                K::Line_3 fitted;
                quality=CGAL::linear_least_squares_fitting_3(r.cbegin(),r.cend(),fitted,anchor,tag);
                direction=vec(fitted.to_vector());
            }
            const auto norm=direction.norm();
            if (!vec(anchor).allFinite() || !direction.allFinite() || !std::isfinite(norm) ||
                !(norm>0.) || !std::isfinite(quality))
                throw std::runtime_error("Native geometry fit is degenerate");
            return {vec(anchor),direction/norm,quality};
        });
    },input);
}

V barycenter(A rows,const Eigen::VectorXd& weights)
{
    const auto input=geometry(rows,0);
    const auto& points=std::get<0>(input);
    if (weights.size()!=rows.rows() || !weights.allFinite() || (weights.cwiseAbs().array()>1e30).any() ||
        weights.sum()==0.)
        throw std::invalid_argument("Expected one finite weight per point and a nonzero total weight");
    // 和原生遍历采用同样的累加顺序，阻止不同求和次序恰好得到原生 0。
    double sum=0.;
    for (Eigen::Index i=0;i<weights.size();++i) sum+=weights(i);
    if (!std::isfinite(sum) || sum==0.) throw std::invalid_argument("Total weight must be representably nonzero");
    auto result=vec(CGAL::barycenter(points.cbegin(),points.cend(),weights.data(),K{}));
    if (!result.allFinite()) throw std::runtime_error("Barycenter cannot be represented");
    return result;
}
} // namespace

NB_MODULE(_measured_geometry,m)
{
    m.def("centroid",&centroid);
    m.def("fit",&fit);
    m.def("barycenter",&barycenter);
}
