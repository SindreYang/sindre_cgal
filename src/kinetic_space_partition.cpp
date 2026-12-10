// CGAL 动态平面片空间分区；返回凸单元、共享多边形面及输入片追溯。
#include "compas.h"
#include <CGAL/Kinetic_space_partition_3.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Linear_cell_complex_for_combinatorial_map.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {
using K=compas::Kernel;
using E=CGAL::Exact_predicates_exact_constructions_kernel;
using KSP=CGAL::Kinetic_space_partition_3<K>;
using Complex=CGAL::Linear_cell_complex_for_combinatorial_map<3,3,
    CGAL::Linear_cell_complex_traits<3,E>,KSP::Linear_cell_complex_min_items>;
using Matrix=compas::RowMatrixXd;
using P=K::Point_3;
using EP=E::Point_3;

auto partition(Eigen::Ref<const Matrix> vertices,Eigen::Ref<const Eigen::VectorXi> ids,
               Eigen::Ref<const Eigen::VectorXi> cuts,int k,double dilation,double tolerance)
{
    const int limit=(std::numeric_limits<int>::max)();
    if (vertices.cols()!=3 || vertices.rows()<3 || !vertices.allFinite()
        || cuts.rows()<2 || cuts(0)!=0 || cuts(cuts.rows()-1)!=ids.rows()
        || vertices.rows()>limit || ids.rows()>limit)
        throw std::invalid_argument("Expected finite vertices and indexed nonempty input patches");
    if (k<1 || !std::isfinite(dilation) || dilation<=1. || dilation>4.
        || !std::isfinite(tolerance) || tolerance<=0. || tolerance>.05)
        throw std::invalid_argument("Invalid kinetic budget, bbox dilation or relative patch tolerance");

    // 仅参与平面片的坐标影响分区域；禁止未使用顶点混入边界定义。
    std::vector<bool> present(vertices.rows(),false);
    for (Eigen::Index i=0;i<ids.rows();++i) {
        if (ids(i)<0 || ids(i)>=vertices.rows())
            throw std::invalid_argument("Kinetic patch index out of range");
        present[ids(i)]=true;
    }
    if (std::find(present.begin(),present.end(),false)!=present.end())
        throw std::invalid_argument("Kinetic input contains unused vertices");

    Eigen::Vector3d mid;
    for (int j=0;j<3;++j) {
        const auto a=vertices.col(j).minCoeff(), b=vertices.col(j).maxCoeff();
        if (!(b>a)) throw std::invalid_argument("Kinetic partition needs positive extent along all axes");
        mid(j)=std::midpoint(a,b);
    }
    const Matrix local=vertices.rowwise()-mid.transpose();
    const double scale=local.cwiseAbs().maxCoeff();
    if (!(std::isfinite(scale) && scale>0.))
        throw std::invalid_argument("Kinetic vertices are not representable at a common scale");
    std::vector<P> points;
    points.reserve(vertices.rows());
    for (Eigen::Index i=0;i<vertices.rows();++i)
        points.emplace_back(local(i,0)/scale,local(i,1)/scale,local(i,2)/scale);

    std::vector<std::vector<std::size_t>> patches;
    std::vector<Eigen::Vector4d> support;
    for (Eigen::Index i=1;i<cuts.rows();++i) {
        const int start=cuts(i-1), end=cuts(i);
        if (start<0 || end<start || end>ids.rows() || (end-start)<3)
            throw std::invalid_argument("Each kinetic patch must have at least three valid indices");
        std::set<P,K::Less_xyz_3> seen;
        std::vector<P> sample;
        auto& indices=patches.emplace_back();
        for (int j=start;j<end;++j) {
            const auto& p=points[ids(j)];
            if (!seen.insert(p).second) throw std::invalid_argument("Repeated position within a kinetic patch");
            sample.push_back(p);
            indices.push_back(static_cast<std::size_t>(ids(j)));
        }
        if (std::all_of(sample.begin()+2,sample.end(),[&](const P& p) { return CGAL::collinear(sample[0],sample[1],p); }))
            throw std::invalid_argument("Kinetic planar patch is collinear");
        K::Plane_3 fitted;
        CGAL::linear_least_squares_fitting_3(sample.begin(),sample.end(),fitted,CGAL::Dimension_tag<0>());
        const Eigen::Vector3d n(fitted.a(),fitted.b(),fitted.c());
        const double norm=n.stableNorm();
        if (!(std::isfinite(norm) && norm>0. && std::isfinite(fitted.d())))
            throw std::invalid_argument("Cannot determine a finite kinetic patch support plane");
        Eigen::Vector4d coeff(fitted.a(),fitted.b(),fitted.c(),fitted.d());
        coeff/=norm;
        double max_deviation=0.;
        for (auto p:sample)
            max_deviation=(std::max)(max_deviation,std::abs(coeff(0)*p.x()+coeff(1)*p.y()+coeff(2)*p.z()+coeff(3)));
        if (max_deviation>tolerance)
            throw std::invalid_argument("Kinetic input patch is outside its planarity tolerance");
        for (const auto& q:support) {
            const double sign=q.head<3>().dot(coeff.head<3>())>=0.?1.:-1.;
            if ((q-sign*coeff).cwiseAbs().maxCoeff()<1e-10)
                throw std::invalid_argument("Coplanar input patches must be merged before partitioning");
        }
        support.push_back(coeff);
    }

    KSP native;
    native.insert(points,patches);
    if (native.input_planes().size()!=patches.size())
        throw std::runtime_error("CGAL dropped a kinetic input support plane");
    // 当前接口不启用 octree 重分区，因此面只来源于输入支持面或轴对齐边界。
    native.initialize(CGAL::parameters::bbox_dilation_ratio(dilation).reorient_bbox(false)
                      .max_octree_depth(std::size_t(0)));
    native.partition(static_cast<std::size_t>(k));
    const auto n= native.number_of_volumes();
    if (!n || n>10000)
        throw std::runtime_error("CGAL kinetic partition returned no usable volumes");
    Complex lcc;
    native.get_linear_cell_complex(lcc);
    if (!lcc.is_valid() || lcc.one_dart_per_cell<3>().size()!=n)
        throw std::runtime_error("CGAL kinetic partition could not export a valid cell complex");

    std::vector<EP> centers(n);
    std::vector<E::FT> volume(n,E::FT(0));
    std::vector<bool> volume_seen(n,false);
    for (auto& x:lcc.one_dart_per_cell<3>()) {
        const auto d=lcc.dart_descriptor(x);
        const auto info=lcc.info<3>(d);
        if (info.volume_id>=n || volume_seen[info.volume_id])
            throw std::runtime_error("CGAL kinetic volume indices are inconsistent");
        centers[info.volume_id]=info.barycenter;
        volume_seen[info.volume_id]=true;
    }
    std::map<EP,int> vertex_map;
    std::vector<int> flat, offsets{0};
    const auto nf=lcc.one_dart_per_cell<2>().size();
    if (nf>50000)
        throw std::overflow_error("CGAL kinetic output too large for int32 indices");
    compas::RowMatrixXi adjacency(nf,2);
    Eigen::VectorXi source(nf), initial(nf);
    int r=0;
    for (auto& x:lcc.one_dart_per_cell<2>()) {
        const auto d=lcc.dart_descriptor(x);
        const auto index=lcc.info<3>(d).volume_id;
        const auto opposite=lcc.is_free<3>(d)?-1:static_cast<int>(lcc.info<3>(lcc.beta<3>(d)).volume_id);
        if (index>=n || opposite>=static_cast<int>(n) || static_cast<int>(index)==opposite)
            throw std::runtime_error("Invalid kinetic face-volume incidence");
        const auto info=lcc.info<2>(d);
        const int provenance=static_cast<int>(info.input_polygon_index);
        if (provenance < -6 || provenance>=static_cast<int>(patches.size()))
            throw std::runtime_error("CGAL returned unsupported kinetic face lineage");
        std::vector<EP> polygon;
        auto edge=d;
        do {
            if (lcc.is_free<2>(edge))
                throw std::runtime_error("CGAL kinetic volume shell contains an open edge");
            polygon.push_back(lcc.point(edge));
            edge=lcc.beta<1>(edge);
        } while (edge!=d);
        if (polygon.size()<3 || std::set<EP>(polygon.begin(),polygon.end()).size()!=polygon.size())
            throw std::runtime_error("Degenerate CGAL kinetic facet");
        E::FT sum(0);
        for (std::size_t j=2;j<polygon.size();++j)
            sum+=CGAL::volume(centers[index],polygon[0],polygon[j-1],polygon[j]);
        if (sum==0) throw std::runtime_error("Zero kinetic facet pyramid volume");
        if (sum<0) { std::reverse(polygon.begin(),polygon.end()); sum=-sum; }
        volume[index]+=sum;
        if (opposite>=0) {
            E::FT other(0);
            for (std::size_t j=2;j<polygon.size();++j)
                other+=CGAL::volume(centers[opposite],polygon[0],polygon[j],polygon[j-1]);
            if (other<=0)
                throw std::runtime_error("Kinetic facet does not separate its adjacent volumes");
            volume[opposite]+=other;
        }

        if (polygon.size()>400000-flat.size())
            throw std::overflow_error("CGAL kinetic face indices exceed int32 capacity");
        for (const auto& p:polygon) {
            const auto [it,inserted]=vertex_map.emplace(p,static_cast<int>(vertex_map.size()));
            flat.push_back(it->second);
        }
        offsets.push_back(static_cast<int>(flat.size()));
        adjacency.row(r)<<static_cast<int>(index),opposite;
        source(r)=provenance;
        initial(r++)=info.part_of_initial_polygon;
    }
    Matrix out_v(vertex_map.size(),3), out_centers(n,3);
    Eigen::VectorXd out_volumes(n);
    const auto coords=[&](const EP& p) {
        return Eigen::RowVector3d(std::fma(scale,CGAL::to_double(p.x()),mid.x()),
                                  std::fma(scale,CGAL::to_double(p.y()),mid.y()),
                                  std::fma(scale,CGAL::to_double(p.z()),mid.z()));
    };
    std::set<std::tuple<double,double,double>> seen;
    for (const auto& [p,i]:vertex_map) {
        const auto q=coords(p);
        if (!q.allFinite() || !seen.emplace(q.x(),q.y(),q.z()).second)
            throw std::runtime_error("CGAL kinetic vertices collapse or overflow in float64");
        out_v.row(i)=q;
    }
    for (std::size_t i=0;i<n;++i) {
        out_centers.row(i)=coords(centers[i]);
        out_volumes(i)=((CGAL::to_double(volume[i])*scale)*scale)*scale;
        if (!std::isfinite(out_volumes(i)) || out_volumes(i)<=0. || !out_centers.row(i).allFinite())
            throw std::runtime_error("CGAL kinetic output volume or center is not representable");
    }
    const Eigen::VectorXi result_flat=Eigen::Map<Eigen::VectorXi>(flat.data(),flat.size());
    const Eigen::VectorXi result_offsets=Eigen::Map<Eigen::VectorXi>(offsets.data(),offsets.size());
    return std::make_tuple(std::move(out_v),result_flat,result_offsets,std::move(adjacency),
                           std::move(source),std::move(initial),std::move(out_centers),std::move(out_volumes));
}
}

NB_MODULE(_kinetic_space_partition,m)
{
    nb::exception<CGAL::KSP_3::internal::Invalid_partition_face>(m,"InvalidTopology",PyExc_RuntimeError);
    m.def("partition",&partition);
}
