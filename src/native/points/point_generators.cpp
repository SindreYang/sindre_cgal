// 有种子的 CGAL 原生随机生成与规则样点。
#include "point_generators_contract.h"
#include <CGAL/Cartesian_d.h>
#include <CGAL/Polygon_2_algorithms.h> // Supplies orientation_2 for random_polygon_2.
#include <CGAL/function_objects.h>
#include <CGAL/Random_convex_set_traits_2.h>
#include <CGAL/convex_hull_2.h>
#include <CGAL/point_generators_2.h>
#include <CGAL/point_generators_3.h>
#include <CGAL/point_generators_d.h>
#include <CGAL/random_convex_set_2.h>
#include <CGAL/random_polygon_2.h>
#include <CGAL/random_selection.h>
#include <limits>
#include <numeric>

namespace {
using namespace cgal_generator;
using P2=K::Point_2;
using P3=K::Point_3;
using PD=CGAL::Cartesian_d<double>::Point_d;

std::vector<P2> pts2(A x)
{
    check_coordinates(x,2);
    std::vector<P2> p;
    for(Eigen::Index i=0;i<x.rows();++i) p.emplace_back(x(i,0),x(i,1));
    return p;
}

D shape(int n,int dim,int kind,double r,unsigned seed)
{
    check_count(n,dim);
    check_radius(r);
    CGAL::Random rng(seed);
    if(dim==2) {
        if(kind==0) return sample(CGAL::Random_points_in_square_2<P2>(r,rng),n,dim);
        if(kind==1) return sample(CGAL::Random_points_in_disc_2<P2>(r,rng),n,dim);
        if(kind==2) return sample(CGAL::Random_points_on_circle_2<P2>(r,rng),n,dim);
        if(kind==3) return sample(CGAL::Random_points_on_square_2<P2>(r,rng),n,dim);
    } else if(dim==3) {
        if(kind==0) return sample(CGAL::Random_points_in_cube_3<P3>(r,rng),n,dim);
        if(kind==1) return sample(CGAL::Random_points_in_sphere_3<P3>(r,rng),n,dim);
        if(kind==2) return sample(CGAL::Random_points_on_sphere_3<P3>(r,rng),n,dim);
    } else {
        if(kind==0) return sample(CGAL::Random_points_in_cube_d<PD>(dim,r,rng),n,dim);
        if(kind==1) return sample(CGAL::Random_points_in_ball_d<PD>(dim,r,rng),n,dim);
        if(kind==2) return sample(CGAL::Random_points_on_sphere_d<PD>(dim,r,rng),n,dim);
    }
    throw std::invalid_argument("Unsupported random domain in the selected dimension");
}

D grid(int n,int dim,double r)
{
    check_count(n,dim);
    check_radius(r);
    if(n==0) return D(0,dim);
    // CGAL 6.2.1 任意维网格 n=1 的步长会除以零。
    if(n==1) return D::Constant(1,dim,-r);
    if(dim==2) {
        std::vector<P2> p;
        CGAL::points_on_square_grid_2(r,n,std::back_inserter(p),CGAL::Creator_uniform_2<double,P2>());
        return matrix(p,dim);
    }
    if(dim==3) {
        std::vector<P3> p;
        // 显式取三维重载以避开默认重载的旧版二维转发。
        CGAL::points_on_cube_grid_3(r,n,std::back_inserter(p),CGAL::Creator_uniform_3<double,P3>());
        return matrix(p,dim);
    }
    // 上游以 int 计算每轴格点数的幂；限制该内部表示，不只限制数组规模。
    if(dim>24) throw std::invalid_argument("Native grid supports up to 24 dimensions");
    auto bound=[&](long long m) {
        long long cap=1;
        for(int j=0;j<dim;++j) {
            if (cap>std::numeric_limits<int>::max()/m) throw std::invalid_argument("Native grid size overflows");
            cap*=m;
        }
        return cap;
    };
    long long m=1;
    while(bound(m)<n) ++m;
    std::vector<PD> p;
    auto create=[dim](auto begin,auto end) {return PD(dim,begin,end);};
    CGAL::points_on_cube_grid_d(dim,r,n,std::back_inserter(p),create);
    return matrix(p,dim);
}

D segment(A endpoints,int n,bool regular,unsigned seed)
{
    check_count(n,endpoints.cols());
    check_coordinates(endpoints,endpoints.cols());
    if(endpoints.rows()!=2) throw std::invalid_argument("Expected two segment endpoints");
    if(n==0) return D(0,endpoints.cols());
    CGAL::Random rng(seed);
    if(endpoints.cols()==2) {
        const auto p=pts2(endpoints);
        if(!regular) return sample(CGAL::Random_points_on_segment_2<P2>(p[0],p[1],rng),n,2);
        if(n==1) return endpoints.topRows(1);
        std::vector<P2> out;
        CGAL::points_on_segment_2(p[0],p[1],n,std::back_inserter(out));
        return matrix(out,2);
    }
    if(endpoints.cols()==3 && !regular) {
        const P3 p(endpoints(0,0),endpoints(0,1),endpoints(0,2)),q(endpoints(1,0),endpoints(1,1),endpoints(1,2));
        return sample(CGAL::Random_points_on_segment_3<P3>(p,q,rng),n,3);
    }
    throw std::invalid_argument("Regular segment samples require two-dimensional endpoints");
}

D polygon(int n,double radius,int kind,unsigned seed)
{
    check_radius(radius);
    if(n<3 || n>10000 || (kind==1 && n>3000))
        throw std::invalid_argument("A polygon needs at least three points within the generation limit");
    CGAL::Random rng(seed);
    CGAL::Random_points_in_disc_2<P2> gen(1.,rng);
    std::vector<P2> out;
    if(kind==0)
        CGAL::random_convex_set_2(n,std::back_inserter(out),gen,CGAL::Random_convex_set_traits_2<K>());
    else if(kind==1)
        CGAL::random_polygon_2(n,std::back_inserter(out),gen);
    else if(kind==2) {
        std::vector<P2> p;
        p.reserve(n);
        for(int i=0;i<n;++i,++gen) p.push_back(*gen);
        CGAL::convex_hull_2(p.begin(),p.end(),std::back_inserter(out));
    } else throw std::invalid_argument("Unknown polygon generator");
    return matrix(out,2)*radius;
}

D perturb(A x,double dx,double dy,unsigned seed)
{
    if(!std::isfinite(dx)||!std::isfinite(dy)||dx<0.||dy<0.||dx>1e50||dy>1e50)
        throw std::invalid_argument("Perturbation bounds must be nonnegative and representable");
    auto p=pts2(x);
    CGAL::Random rng(seed);
    CGAL::perturb_points_2(p.begin(),p.end(),dx,dy,rng);
    return matrix(p,2);
}

Eigen::VectorXi choose(int count,int n,unsigned seed)
{
    check_count(n,1);
    if(count<=0 || count>2'000'000) throw std::invalid_argument("Invalid input size");
    std::vector<int> ids(count);
    std::iota(ids.begin(),ids.end(),0);
    Eigen::VectorXi result(n);
    CGAL::Random rng(seed);
    if(n) CGAL::random_selection(ids.begin(),ids.end(),n,result.data(),rng);
    return result;
}

D collinear(A x,int n,unsigned seed)
{
    check_count(n,2);
    const auto p=pts2(x);
    std::vector<P2> out;
    CGAL::Random rng(seed);
    CGAL::random_collinear_points_2(p.begin(),p.end(),n,std::back_inserter(out),rng);
    return matrix(out,2);
}
} // namespace

NB_MODULE(_point_generators,m)
{
    m.def("shape",&shape);
    m.def("grid",&grid);
    m.def("segment",&segment);
    m.def("polygon",&polygon);
    m.def("perturb",&perturb);
    m.def("choose",&choose);
    m.def("collinear",&collinear);
}
