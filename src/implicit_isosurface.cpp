// 同步评估调用方提供的连续标量函数与梯度，CGAL 原生等值面。
#include "isosurface_output.h"
#include <nanobind/stl/array.h>
#include <nanobind/stl/pair.h>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/Isosurfacing_3/Cartesian_grid_3.h>
#include <CGAL/Isosurfacing_3/Dual_contouring_domain_3.h>
#include <CGAL/Isosurfacing_3/Finite_difference_gradient_3.h>
#include <CGAL/Isosurfacing_3/Marching_cubes_domain_3.h>
#include <CGAL/Isosurfacing_3/Value_function_3.h>
#include <CGAL/Isosurfacing_3/dual_contouring_3.h>
#include <CGAL/Isosurfacing_3/edge_intersection_oracles_3.h>
#include <CGAL/Isosurfacing_3/marching_cubes_3.h>
#include <array>
#include <cmath>
#include <functional>
#include <stdexcept>
#include <utility>

namespace {
namespace IS=CGAL::Isosurfacing;
using K=CGAL::Simple_cartesian<double>;
using Point=K::Point_3;
using Vector=K::Vector_3;
using Grid=IS::Cartesian_grid_3<K>;
using Values=IS::Value_function_3<Grid>;
using Mat=compas::RowMatrixXd;
using Int=compas::RowMatrixXi;
using Polygon=std::vector<std::vector<std::size_t>>;

// CGAL 6.2.1 的 MC/TMC 在计算顶点时绕过域的交点 oracle，直接调用
// vertex_interpolation。只在用户显式选择二分时由 traits 的 ADL 重载
// 接回原生 Dichotomy，并同时给 TMC 返回边上的真实局部坐标。
struct BisectTraits : K {
    using Geom_traits=K;
    IS::Dichotomy_edge_intersection oracle;
    std::function<double(const K::Point_3&)> value;
    const K& geom_traits() const { return *this; }
};

std::pair<Point,double> vertex_interpolation(const Point& a,const Point& b,
                                            double u,double v,double level,const BisectTraits& gt)
{
    // 保留 MC 对命中端点的微移及全等值边约定。微移后的异号不保证原场有根。
    const auto singular=[&](double val,const Point& p) {
        return val==level || (val==level-1e-8 && std::abs(gt.value(p)-level)<1e-8);
    };
    if (singular(u,a) || singular(v,b))
        return IS::internal::vertex_interpolation<K>(a,b,u,v,level,gt);
    Point p;
    if (!gt.oracle(a,b,u,v,gt,level,p))
        throw std::runtime_error("Marching cubes edge does not bracket the isovalue");
    for (int i=0;i<3;++i) {
        if (a[i]!=b[i]) return {p,(p[i]-a[i])/(b[i]-a[i])};
    }
    throw std::runtime_error("Degenerate marching cubes grid edge");
}

// 6.2.1 Gradient_function_3 的格点重载引用临时向量；用按值的概念适配器。
struct Gradient {
    using PT=IS::partition_traits<Grid>;
    using vertex_descriptor=typename PT::vertex_descriptor;
    using Geom_traits=K;
    using Point_3=K::Point_3;
    using Vector_3=K::Vector_3;
    const Grid& grid;
    std::function<Vector(const Point&)> fn;

    Vector operator()(const Point& p) const {return fn(p);}
    Vector operator()(const vertex_descriptor& v) const {return fn(PT::point(v,grid));}
};

template<class Oracle>
void run(const Grid& grid,const Values& values,const Gradient& gradient,const Oracle& oracle,
         double level,int method,bool native_tri,bool constrain,std::vector<Point>& vertices,Polygon& faces)
{
    if (method==2) {
        IS::Dual_contouring_domain_3 domain(grid,values,gradient,oracle);
        IS::dual_contouring<CGAL::Sequential_tag>(domain,level,vertices,faces,
            CGAL::parameters::do_not_triangulate_faces(!native_tri).constrain_to_cell(constrain));
    } else {
        IS::Marching_cubes_domain_3 domain(grid,values,oracle);
        IS::marching_cubes<CGAL::Sequential_tag>(domain,level,vertices,faces,
            CGAL::parameters::use_topologically_correct_marching_cubes(method==1));
    }
}

std::pair<Mat,Int> implicit(
    const nb::callable& scalar,const nb::object& gradient,const Mat& box,const std::array<int,3>& resolution,
    double level,int method,bool quads,bool native_tri,bool constrain,bool bisection,int steps,
    double tolerance,double delta,int max_queries)
{
    if (box.rows()!=2 || box.cols()!=3 || !box.allFinite() || box.cwiseAbs().maxCoeff()>1e100
        || !std::isfinite(level) || std::abs(level)>1e120 || method<0 || method>2
        || (!gradient.is_none() && !PyCallable_Check(gradient.ptr())) || steps<1 || steps>96
        || !(tolerance>0.) || !std::isfinite(tolerance) || tolerance>1.
        || max_queries<1 || max_queries>50000000)
        throw std::invalid_argument("Invalid implicit isosurface coordinates, callbacks, or reconstruction budget");
    if ((quads && method!=2) || (native_tri && (method!=2 || quads)) || (!constrain && method!=2)
        || (method!=2 && (!gradient.is_none() || delta!=0.)) || (!gradient.is_none() && delta!=0.))
        throw std::invalid_argument("Incompatible implicit isosurface controls");

    std::size_t rows=1;
    double min_spacing=(std::numeric_limits<double>::max)();
    for (int i=0;i<3;++i) {
        if (resolution[i]<2 || resolution[i]>512 || !(box(1,i)>box(0,i)))
            throw std::invalid_argument("Each axis needs increasing bounds and 2 to 512 samples");
        rows*=std::size_t(resolution[i]);
        const double step=(box(1,i)-box(0,i))/(resolution[i]-1);
        if (!std::isfinite(step) || step<=0. || !(box(0,i)+step>box(0,i)) || !(box(1,i)-step<box(1,i)))
            throw std::invalid_argument("Grid coordinates cannot be represented distinctly");
        min_spacing=(std::min)(min_spacing,step);
    }
    if (rows>2000000u) throw std::overflow_error("Implicit grid exceeds the sample count budget");
    if (method==2 && gradient.is_none()) {
        if (delta==0.) delta=min_spacing*.001;
        if (!(delta>0.) || !std::isfinite(delta) || delta>1e100 || delta<1e-140)
            throw std::invalid_argument("Finite-difference step is outside usable float64 range");
        for (int i=0;i<3;++i)
            if (!(box(0,i)-delta<box(0,i)) || !(box(1,i)+delta>box(1,i)))
                throw std::invalid_argument("Finite-difference step is not representable at grid coordinates");
    }

    // 保持 GIL，避免让 Python 回调越过线程或隔离进程边界。
    int queries=0;
    const auto sample=[&](const Point& p) {
        if (++queries>max_queries) throw std::overflow_error("Implicit callback evaluation budget exceeded");
        const double value=nb::cast<double>(scalar(p.x(),p.y(),p.z()));
        if (!std::isfinite(value) || std::abs(value)>1e120)
            throw std::invalid_argument("A scalar callback returned a non-finite or unrepresentable value");
        return value;
    };

    const CGAL::Bbox_3 bbox(box(0,0),box(0,1),box(0,2),box(1,0),box(1,1),box(1,2));
    const std::array<std::size_t,3> dims{
        std::size_t(resolution[0]),std::size_t(resolution[1]),std::size_t(resolution[2])};
    Grid grid(bbox,dims);
    Values values(sample,grid);
    std::function<Vector(const Point&)> query_gradient;
    if (method==2 && gradient.is_none()) {
        const IS::Finite_difference_gradient_3<K> estimate(sample,delta);
        query_gradient=[estimate](const Point& p) {
            const auto v=estimate(p);
            const auto length=v.squared_length();
            if (!std::isfinite(length) || !(length>0.))
                throw std::invalid_argument("Numerical gradient is zero or non-finite at an edge intersection");
            return v;
        };
    } else if (method==2) {
        query_gradient=[&](const Point& p) {
            if (++queries>max_queries) throw std::overflow_error("Implicit callback evaluation budget exceeded");
            const auto g=nb::cast<std::array<double,3>>(gradient(p.x(),p.y(),p.z()));
            const double length=std::hypot(g[0],g[1],g[2]);
            if (!(length>0.) || !std::isfinite(length))
                throw std::invalid_argument("A gradient callback returned a zero or non-finite vector");
            return Vector(g[0]/length,g[1]/length,g[2]/length);
        };
    }
    const Gradient adapter{grid,std::move(query_gradient)};
    std::vector<Point> vertices;
    Polygon faces;
    if (bisection && method!=2) {
        const BisectTraits traits{K{},IS::Dichotomy_edge_intersection(static_cast<unsigned>(steps),tolerance),sample};
        using MCGrid=IS::Cartesian_grid_3<BisectTraits>;
        const MCGrid cells(bbox,dims,traits);
        const IS::Value_function_3<MCGrid> sampled(sample,cells);
        const auto domain=IS::create_marching_cubes_domain_3(cells,sampled,traits.oracle);
        IS::marching_cubes<CGAL::Sequential_tag>(domain,level,vertices,faces,
            CGAL::parameters::use_topologically_correct_marching_cubes(method==1));
    } else if (bisection)
        run(grid,values,adapter,IS::Dichotomy_edge_intersection(steps,tolerance),
            level,method,native_tri,constrain,vertices,faces);
    else
        run(grid,values,adapter,IS::Linear_interpolation_edge_intersection(),
            level,method,native_tri,constrain,vertices,faces);
    return isosurface_output::format(vertices,faces,method,quads,native_tri);
}
}

NB_MODULE(_implicit_isosurface,m)
{
    // None selects finite differences (DC) or no gradient (MC/TMC); callbacks keep the GIL.
    m.def("extract",&implicit,"scalar"_a,"gradient"_a.none(),"bounds"_a,"resolution"_a,
          "level"_a,"method"_a,"quads"_a,"native_tri"_a,"constrain"_a,"bisection"_a,
          "steps"_a,"tolerance"_a,"delta"_a,"max_queries"_a);
}
