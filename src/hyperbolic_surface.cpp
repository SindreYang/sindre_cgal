// 精确有理坐标描述的一类属二曲面，与固定 Bolza 多点剖分不同。
#include "compas.h"
#include <CGAL/Exact_rational.h>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/Hyperbolic_Delaunay_triangulation_traits_2.h>
#include <CGAL/Hyperbolic_surface_traits_2.h>
#include <CGAL/Hyperbolic_isometry_2.h>
#include <CGAL/Hyperbolic_fundamental_domain_factory_2.h>
#include <CGAL/Triangulation_on_hyperbolic_surface_2.h>
#include <nanobind/stl/vector.h>
#include <array>
#include <cmath>
#include <map>
#include <stdexcept>
#include <sstream>

namespace {
using Rational = CGAL::Exact_rational;
using Kernel = CGAL::Simple_cartesian<Rational>;
using Parent = CGAL::Hyperbolic_Delaunay_triangulation_traits_2<Kernel>;
using Traits = CGAL::Hyperbolic_surface_traits_2<Parent>;
using Tri = CGAL::Triangulation_on_hyperbolic_surface_2<Traits>;
using Point = Tri::Point;
using Complex = Traits::Complex;
using Domain = Tri::Domain;

std::vector<std::string> generate(unsigned int seed)
{
    CGAL::Hyperbolic_fundamental_domain_factory_2<Traits> factory;
    const auto domain=factory.make_hyperbolic_fundamental_domain_g2(seed);
    std::vector<std::string> coords;
    coords.reserve(8);
    for (int k=0; k<4; ++k) {
        std::ostringstream x,y;
        x << domain.vertex(k).x();
        y << domain.vertex(k).y();
        coords.push_back(x.str());
        coords.push_back(y.str());
    }
    return coords;
}

Rational rational(const std::string& s)
{
    static const auto digits=[](const std::string& t, std::size_t begin) {
        return t.size()>begin && t.size()-begin<=78 && t[begin]!='0'
            && t.find_first_not_of("0123456789",begin)==std::string::npos;
    };
    const std::size_t sep=s.find('/');
    const auto n=s.substr(0,sep);
    if (!(n=="0" || digits(n,!n.empty() && n[0]=='-' ? 1 : 0))
        || (sep!=std::string::npos && !digits(s,sep+1)))
        throw std::invalid_argument("Expected canonical small rational coordinates");
    const Rational a(n);
    if (sep==std::string::npos) return a;
    return a/Rational(s.substr(sep+1));
}

Domain validated_domain(const std::vector<std::string>& coords)
{
    if (coords.size()!=8) throw std::invalid_argument("Expected four (x,y) rational vertices");
    const Rational one(1);
    std::vector<Point> p;
    std::vector<int> pairs;
    std::array<Point,8> klein;
    std::array<Complex,8> z;
    for (int k=0; k<4; ++k) {
        const Rational x=rational(coords[2*k]), y=rational(coords[2*k+1]);
        const Rational sq=x*x+y*y;
        if (sq<=0 || sq>=one)
            throw std::invalid_argument("Octagon vertices must lie strictly in the Poincare disk and away from the origin");
        p.emplace_back(x,y);
    }
    for (int k=0; k<4; ++k) {
        const Point opposite(-p[k].x(),-p[k].y());
        p.push_back(opposite);
    }
    for (int k=0; k<8; ++k) {
        z[k]=Complex(p[k].x(),p[k].y());
        // Klein 图把测地线转为直线，仍保有有理坐标，可严格验证凸性。
        const Rational den=one+norm(z[k]);
        klein[k]=Point(2*p[k].x()/den,2*p[k].y()/den);
        pairs.push_back((k+4)%8);
    }
    Complex phase(one);
    for (int k=0; k<8; ++k) {
        const int next=(k+1)%8;
        for (int j=0; j<8; ++j) {
            if (j!=k && j!=next && CGAL::orientation(klein[k],klein[next],klein[j])!=CGAL::LEFT_TURN)
                throw std::invalid_argument("The centrally symmetric octagon must be strictly convex and counterclockwise");
        }
        if (k<4) {
            // 半周四个复数因子处于第一象限。其积为负实数恰表示总面积 4π，
            // 即对边等距粘合后唯一的顶点角和为 2π，而不是带锥点的度量。
            const Complex factor=Complex(one)-z[k]*conj(z[next]);
            if (factor.real()<=0 || factor.imag()<=0)
                throw std::invalid_argument("Octagon angular steps must be positive and less than pi");
            phase=phase*factor;
        }
    }
    if (phase.imag()!=0 || phase.real()>=0)
        throw std::invalid_argument("The exact octagon area must be 4 pi for a smooth genus-2 surface");
    return Domain(p,pairs);
}

auto triangulate(const std::vector<std::string>& coords,bool centered)
{
    const auto domain=validated_domain(coords);
    Tri tr(domain);
    if (!tr.is_valid() || !tr.has_anchor())
        throw std::runtime_error("CGAL did not construct a closed anchored hyperbolic triangulation");
    auto& map=tr.combinatorial_map();
    int flips=0;
    // 与 CGAL make_Delaunay 的原生谓词和翻边次序相同，另设有限预算。
    while (true) {
        Tri::Dart_descriptor first=nullptr;
        auto& darts=map.darts();
        for (auto d=darts.begin(); d!=darts.end(); ++d) {
            if (tr.is_Delaunay_flippable(d)) {
                first=d;
                break;
            }
        }
        if (first==nullptr) break;
        if (flips>=128)
            throw std::runtime_error("CGAL Delaunay edge-flip budget exceeded for this octagon");
        tr.flip(first);
        ++flips;
    }
    if (!tr.is_Delaunay() || tr.vertices_range().size()!=1 || tr.edges_range().size()!=9 || tr.faces_range().size()!=6)
        throw std::runtime_error("CGAL output is not a one-vertex closed genus-2 Delaunay triangulation");
    const auto charts=tr.lift(centered);
    if (charts.size()!=6)
        throw std::runtime_error("CGAL did not lift all six triangles of the genus-2 surface");

    compas::RowMatrixXd lifted(6,6);
    compas::RowMatrixXi twin_faces(6,3), twin_sides(6,3), edge_ids(6,3);
    using Dart=Tri::Dart_const_descriptor;
    std::map<Dart,std::pair<int,int>> darts;
    for (int f=0; f<6; ++f) {
        const auto& [d,a,b,c]=charts[f];
        const std::array<Point,3> q={a,b,c};
        Dart cur=d;
        const auto to_klein=[](const Point& r) {
            const Rational den=1+r.x()*r.x()+r.y()*r.y();
            return Point(2*r.x()/den,2*r.y()/den);
        };
        if (CGAL::orientation(to_klein(a),to_klein(b),to_klein(c))!=CGAL::LEFT_TURN)
            throw std::runtime_error("CGAL lifted a non-counterclockwise chart");
        for (int s=0; s<3; ++s) {
            if (!darts.emplace(cur,std::make_pair(f,s)).second)
                throw std::runtime_error("CGAL emitted repeated chart sides");
            cur=tr.const_ccw(cur);
            if (q[s].x()*q[s].x()+q[s].y()*q[s].y()>=1)
                throw std::runtime_error("CGAL lifted a chart outside the unit disk");
            lifted(f,2*s)=CGAL::to_double(q[s].x());
            lifted(f,2*s+1)=CGAL::to_double(q[s].y());
            if (!std::isfinite(lifted(f,2*s)) || !std::isfinite(lifted(f,2*s+1)))
                throw std::runtime_error("CGAL chart coordinates could not be expressed as floats");
        }
        if (cur!=d) throw std::runtime_error("CGAL chart is not triangular");
    }
    edge_ids.setConstant(-1);
    int next_edge=0;
    for (const auto& [d,pair] : darts) {
        const auto twin=tr.const_opposite(d);
        const auto [f,s]=pair;
        const auto [g,t]=darts.at(twin);
        if (twin==d || tr.const_opposite(twin)!=d)
            throw std::runtime_error("CGAL chart sides do not pair into closed edges");
        twin_faces(f,s)=g;
        twin_sides(f,s)=t;
        if (edge_ids(f,s)<0) {
            edge_ids(f,s)=edge_ids(g,t)=next_edge++;
        }
    }
    if (next_edge!=9) throw std::runtime_error("CGAL chart does not have nine edges");
    return std::make_tuple(lifted,twin_faces,twin_sides,edge_ids,flips);
}

using Isometry=CGAL::Hyperbolic_isometry_2<Traits>;
Point disk_point(const std::vector<std::string>& raw)
{
    if(raw.size()!=2) throw std::invalid_argument("Expected two exact disk coordinates");
    const auto x=rational(raw[0]),y=rational(raw[1]);
    if(x*x+y*y>=1) throw std::invalid_argument("An exact hyperbolic point must be inside the disk");
    return Point(x,y);
}
std::vector<std::string> apply_isometry(const Isometry& transform,const std::vector<std::string>& raw)
{
    const auto p=transform.evaluate(disk_point(raw));
    if(p.x()*p.x()+p.y()*p.y()>=1) throw std::runtime_error("An isometry did not preserve the open disk");
    std::ostringstream a,b;a<<p.x();b<<p.y();
    return {a.str(),b.str()};
}
bool domain_valid(const std::vector<std::string>& raw)
{
    Tri tri(validated_domain(raw));
    return tri.is_valid() && tri.has_anchor();
}
}

NB_MODULE(_hyperbolic_surface, m)
{
    m.def("generate",&generate,"seed"_a);
    m.def("triangulate",&triangulate,"coordinates"_a,"centered"_a=false);
    m.def("domain_valid",&domain_valid);
    nb::class_<Isometry>(m,"Isometry")
        .def(nb::init<>())
        .def_static("translation",[](const std::vector<std::string>& raw,bool inverse) {
            return CGAL::hyperbolic_translation<Traits>(disk_point(raw),inverse);
        })
        .def_static("rotation",[](const std::vector<std::string>& direction) {
            // 非零方向的长度无关：用共轭对构造 z -> a/conj(a) * z。
            const auto q=disk_point(direction);
            if(q.x()==0 && q.y()==0) throw std::invalid_argument("A nonzero rotation direction is required");
            const Complex a(q.x(),q.y()),zero(Rational(0));
            return Isometry(a,zero,zero,conj(a));
        })
        .def("apply",&apply_isometry)
        .def("compose",[](const Isometry& first,const Isometry& second){return first*second;});
}
