// CGAL Generator 单纯形采样，保留每个采样点对应的原始面/单元行号。
#include "compas.h"
#include <CGAL/Exact_rational.h>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/point_generators_2.h>
#include <CGAL/point_generators_3.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <tuple>
#include <vector>

namespace {
using V = compas::RowMatrixXd;
using I = compas::RowMatrixXi;
using K = CGAL::Simple_cartesian<double>;
using Q = CGAL::Exact_rational;
using E = CGAL::Simple_cartesian<Q>;
using Result = std::tuple<V,Eigen::VectorXi>;

template<int D,int Arity>
std::vector<Q> weights(const V& vertices,const I& cells)
{
    using Point = std::conditional_t<D==2,E::Point_2,E::Point_3>;
    std::vector<Point> points;
    points.reserve(vertices.rows());
    for (Eigen::Index i=0;i<vertices.rows();++i) {
        if constexpr (D==2) points.emplace_back(vertices(i,0),vertices(i,1));
        else points.emplace_back(vertices(i,0),vertices(i,1),vertices(i,2));
    }
    std::vector<Q> out;
    out.reserve(cells.rows());
    for (Eigen::Index i=0;i<cells.rows();++i) {
        auto p=[&](int j) -> const Point& { return points[cells(i,j)]; };
        Q mass;
        if constexpr (Arity==4) mass=CGAL::abs(CGAL::volume(p(0),p(1),p(2),p(3)));
        else if constexpr (D==3) mass=CGAL::squared_area(p(0),p(1),p(2));
        else {
            const Q area=CGAL::area(p(0),p(1),p(2));
            mass=area*area;
        }
        if (mass==0) throw std::invalid_argument("Degenerate simplex at row "+std::to_string(i));
        out.push_back(std::move(mass));
    }
    return out;
}

template<int D,int Arity,typename Generator>
Result generate(const V& vertices,const I& cells,int count,CGAL::Random& random,Generator& generator)
{
    auto measure=weights<D,Arity>(vertices,cells);
    const auto max_measure=*std::max_element(measure.begin(),measure.end());
    std::vector<double> masses;
    masses.reserve(cells.rows());
    for (const auto& m:measure) {
        const Q scaled=m/max_measure;
        const double r=CGAL::to_double(scaled);
        // 正面积/体积若丢失到 0，不悄悄忽略整块单元。
        if (!(r>0.) || !std::isfinite(r))
            throw std::invalid_argument("Relative simplex measure cannot be represented in float64");
        masses.push_back(Arity==3?std::sqrt(r):r);
    }
    std::vector<int> rows(cells.rows());
    std::iota(rows.begin(),rows.end(),0);
    std::stable_sort(rows.begin(),rows.end(),[&](int a,int b){ return masses[a]<masses[b]; });
    std::vector<double> cdf;
    cdf.reserve(rows.size());
    double total=0;
    // 先累计小权重，避免其在已很大的部分和中舍入消失。
    for (int row:rows) {
        const double next=total+masses[row];
        if (!(next>total)) throw std::runtime_error("A simplex lost its sampling interval to rounding");
        cdf.push_back(next);
        total=next;
    }
    V samples(count,D);
    Eigen::VectorXi owners(count);
    for (int i=0;i<count;++i) {
        const double pick=random.get_double(0.,total);
        auto selected=std::upper_bound(cdf.begin(),cdf.end(),pick);
        // 末值可能被浮点乘法舍入至总和；此时取最后一个有效区间。
        if (selected==cdf.end()) --selected;
        const int row=rows[selected-cdf.begin()];
        owners(i)=row;
        const auto& unit=*generator;
        std::array<double,Arity> bary{};
        bary[0]=1.;
        for (int j=1;j<Arity;++j) { bary[j]=unit[j-1]; bary[0]-=bary[j]; }
        bary[0]=(std::max)(0.,bary[0]);

        // CGAL 在参考单纯形均匀采样；以凸插值映射到原单元，
        // 避免在极大正负坐标之间直接做减法导致溢出。
        samples.row(i)=vertices.row(cells(row,0));
        double accumulated=bary[0];
        for (int j=1;j<Arity;++j) {
            if (bary[j]==0.) continue;
            accumulated+=bary[j];
            const double part=bary[j]/accumulated;
            for (int d=0;d<D;++d)
                samples(i,d)=std::lerp(samples(i,d),vertices(cells(row,j),d),part);
        }
        ++generator;
    }
    if (!samples.allFinite()) throw std::runtime_error("A sampled coordinate is nonfinite");
    return {std::move(samples),std::move(owners)};
}

Result sample(const V& vertices,const I& cells,int count,std::uint32_t seed,bool tetra)
{
    const int arity=tetra?4:3;
    const auto dim=vertices.cols();
    const auto limit=(std::numeric_limits<int>::max)();
    if ((dim!=3 && (tetra || dim!=2)) || !vertices.allFinite() || vertices.rows()>limit
        || cells.cols()!=arity || cells.rows()>limit || count<0)
        throw std::invalid_argument("Invalid simplex array shape, coordinates or sample count");
    if (cells.size() && (cells.minCoeff()<0 || cells.maxCoeff()>=vertices.rows()))
        throw std::invalid_argument("Simplex index out of range");
    if (!cells.rows()) {
        if (count) throw std::invalid_argument("Cannot draw samples from an empty simplex set");
        return {V(0,dim),Eigen::VectorXi(0)};
    }
    CGAL::Random random(seed);
    const K::Point_3 origin(0.,0.,0.), right(1.,0.,0.), up(0.,1.,0.);
    if (tetra) {
        CGAL::Random_points_in_tetrahedron_3<K::Point_3> generator(origin,right,up,K::Point_3(0.,0.,1.),random);
        return generate<3,4>(vertices,cells,count,random,generator);
    }
    if (dim==3) {
        CGAL::Random_points_in_triangle_3<K::Point_3> generator(origin,right,up,random);
        return generate<3,3>(vertices,cells,count,random,generator);
    }
    CGAL::Random_points_in_triangle_2<K::Point_2> generator(K::Point_2(0.,0.),K::Point_2(1.,0.),K::Point_2(0.,1.),random);
    return generate<2,3>(vertices,cells,count,random,generator);
}
}

NB_MODULE(_simplex_sampling,m)
{
    m.def("sample",&sample,"vertices"_a,"cells"_a,"count"_a,"seed"_a,"tetrahedral"_a,
          nb::call_guard<nb::gil_scoped_release>());
}
