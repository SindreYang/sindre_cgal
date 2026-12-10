// CGAL Efficient RANSAC 拟合五类基元，并保留原始点云行号。
#include "compas.h"
#include <CGAL/Shape_detection/Efficient_RANSAC.h>
#include <CGAL/Fuzzy_sphere.h>
#include <CGAL/Kd_tree.h>
#include <CGAL/Random.h>
#include <CGAL/Search_traits_3.h>
#include <array>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <limits>
#include <set>
#include <type_traits>

namespace {
namespace SD = CGAL::Shape_detection;
using K = compas::Kernel;
using P = K::Point_3;
using V = K::Vector_3;
using M = compas::RowMatrixXd;
using Rows = Eigen::Ref<const M>;
using Vec = Eigen::Vector3d;

// RANSAC 的预处理在原数组内置换记录，行号必须与坐标和法向一同移动。
struct Sample {
    P point;
    V normal;
    int row;
};

template<class T, T Sample::*field>
struct Map {
    using key_type=Sample;
    using value_type=T;
    using reference=const T&;
    using category=boost::read_write_property_map_tag;
    friend reference get(const Map&,const Sample& sample) { return sample.*field; }
    friend void put(const Map&,Sample& sample,const T& value) { sample.*field=value; }
};
using Samples=std::vector<Sample>;
using Traits=SD::Efficient_RANSAC_traits<K,Samples,Map<P,&Sample::point>,Map<V,&Sample::normal>>;
using Engine=SD::Efficient_RANSAC<Traits>;
using Plane=SD::Plane<Traits>;
using Sphere=SD::Sphere<Traits>;
using Cylinder=SD::Cylinder<Traits>;
using Cone=SD::Cone<Traits>;
using Torus=SD::Torus<Traits>;

template<class PointOrVector>
Vec xyz(const PointOrVector& p) { return Vec(p.x(),p.y(),p.z()); }

template<class Native>
class SpatialShape final : public Native {
    bool supports_connected_component() const override { return false; }

    void create_shape(const std::vector<std::size_t>& ids) override {
        Native::create_shape(ids);
        if constexpr (std::is_same_v<Native,Sphere>) {
            if (this->m_is_valid)
                return;
            // CGAL 的球面初始样本检验使用有符号法向点积，而后续采用绝对值。
            // 只重试三个候选样本的符号组合；恢复内部数据后继续原生评分。
            struct Normals {
                std::array<Sample*,3> rows;
                std::array<V,3> values;
                ~Normals() { for (int i=0;i<3;++i) rows[i]->normal=values[i]; }
            } restore{{&(this->m_first[ids[0]]),&(this->m_first[ids[1]]),&(this->m_first[ids[2]])},
                      {this->m_first[ids[0]].normal,this->m_first[ids[1]].normal,this->m_first[ids[2]].normal}};
            constexpr std::array masks{7,1,2,4,3,5,6};
            for (const auto mask : masks) {
                for (int i=0;i<3;++i)
                    restore.rows[i]->normal=(mask&(1<<i)) ? -restore.values[i] : restore.values[i];
                Native::create_shape(ids);
                if (this->m_is_valid)
                    return;
            }
        }
    }

    std::size_t connected_component(std::vector<std::size_t>& ids,double epsilon) override {
        if (ids.size()<=1)
            return this->m_score=ids.size();
        Vec lo=xyz(this->point(ids.front())), hi=lo;
        for (const auto id : ids) {
            const Vec x=xyz(this->point(id));
            lo=lo.cwiseMin(x);
            hi=hi.cwiseMax(x);
        }
        if ((hi-lo).stableNorm()<epsilon)
            return this->m_score=ids.size();

        // 用 CGAL 已有的三维 kd-tree 策略，避免无限大拟合曲面产生稠密位图。
        const std::size_t total=ids.size();
        Native::connected_component(ids,epsilon);
        if (ids.size()==total) {
            // CGAL 6.2.1 全为孤立点时以标签 0 建结果，会把全部孤点误当一个簇。
            using Search=CGAL::Search_traits_3<K>;
            std::vector<P> points;
            points.reserve(ids.size());
            for (const auto id : ids) points.push_back(this->point(id));
            const CGAL::Kd_tree<Search> tree(points.begin(),points.end());
            bool pair=false;
            std::vector<P> hits;
            for (const auto& p : points) {
                hits.clear();
                tree.search(std::back_inserter(hits),CGAL::Fuzzy_sphere<Search>(p,epsilon));
                if (hits.size()>1) {pair=true; break;}
            }
            if (!pair) ids.resize(1);
        }
        return this->m_score=ids.size();
    }
};

class SeedScope {
    CGAL::Random& rng_=CGAL::get_default_random();
    const CGAL::Random old_=rng_;
public:
    explicit SeedScope(std::uint32_t seed) { rng_=CGAL::Random(seed); }
    ~SeedScope() { rng_=old_; }
};

Vec unit(Vec direction)
{
    const double length=direction.stableNorm();
    if (!std::isfinite(length) || length==0)
        throw std::runtime_error("CGAL returned an invalid primitive direction");
    return direction/length;
}

auto detect(Rows points,Rows normals,int mask,int min_points,double epsilon,double cluster,
            double normal_angle,double probability,std::uint32_t seed)
{
    const auto n=points.rows();
    if (points.cols()!=3 || normals.cols()!=3 || normals.rows()!=n
        || n>(std::numeric_limits<int>::max)() || !points.allFinite() || !normals.allFinite())
        throw std::invalid_argument("Expected finite Nx3 points and normals");
    if (mask<1 || mask>31 || min_points<10
        || !std::isfinite(epsilon) || epsilon<=0 || !std::isfinite(cluster) || cluster<=0
        || !std::isfinite(normal_angle) || normal_angle<0 || normal_angle>90
        || !std::isfinite(probability) || probability<=0 || probability>=1)
        throw std::invalid_argument("Invalid RANSAC method, minimum count, tolerances or probability");

    Eigen::VectorXi labels=Eigen::VectorXi::Constant(n,-1);
    for (Eigen::Index i=0;i<n;++i)
        if (normals.row(i).cwiseAbs().maxCoeff()==0)
            throw std::invalid_argument("Input normals must be nonzero");
    if (n==0)
        return std::make_tuple(std::move(labels),Eigen::VectorXi(0),M(0,8));

    const Vec lo=points.colwise().minCoeff(), hi=points.colwise().maxCoeff(), span=hi-lo;
    const double scale=span.maxCoeff();
    if (!span.allFinite() || (scale==0 && n>1))
        throw std::invalid_argument("Point extent is unusable at float64 precision");
    if (scale==0)
        return std::make_tuple(std::move(labels),Eigen::VectorXi(0),M(0,8));
    const Vec center=lo+span/2;
    Samples data;
    data.reserve(n);
    std::set<std::array<double,3>> seen;
    for (Eigen::Index i=0;i<n;++i) {
        const Vec p=(points.row(i).transpose()-center)/scale;
        const Vec raw=normals.row(i);
        const Vec v=(raw/raw.cwiseAbs().maxCoeff()).normalized();
        if (!seen.emplace(std::array<double,3>{p.x(),p.y(),p.z()}).second)
            throw std::invalid_argument("Input positions must be distinct at a common scale");
        data.push_back({P(p.x(),p.y(),p.z()),V(v.x(),v.y(),v.z()),static_cast<int>(i)});
    }
    if (n<min_points)
        return std::make_tuple(std::move(labels),Eigen::VectorXi(0),M(0,8));

    Engine detector;
    detector.set_input(data);
    if (mask&1) detector.add_shape_factory<SpatialShape<Plane>>();
    if (mask&2) detector.add_shape_factory<SpatialShape<Sphere>>();
    if (mask&4) detector.add_shape_factory<SpatialShape<Cylinder>>();
    if (mask&8) detector.add_shape_factory<SpatialShape<Cone>>();
    if (mask&16) detector.add_shape_factory<SpatialShape<Torus>>();
    Engine::Parameters options;
    options.epsilon=epsilon/scale;
    options.cluster_epsilon=cluster/scale;
    const double eps2=9*options.epsilon*options.epsilon;
    const double cluster2=options.cluster_epsilon*options.cluster_epsilon;
    if (!(eps2>0 && cluster2>0) || !std::isfinite(eps2) || !std::isfinite(cluster2))
        throw std::invalid_argument("RANSAC tolerances are not usable at the point cloud scale");
    options.min_points=static_cast<std::size_t>(min_points);
    options.probability=probability;
    options.normal_threshold=normal_angle==90 ? 0. : std::cos(normal_angle*CGAL_PI/180.);

    SeedScope random(seed);
    // 用 CGAL 默认固定深度先构造八叉树；否则上游子采样包围盒过小时，
    // log2(包围盒直径 / cluster) 的负数会转为无符号深度。
    if (!detector.preprocess() || !detector.detect(options))
        throw std::runtime_error("CGAL Efficient RANSAC did not complete");

    const auto models=detector.shapes();
    const Eigen::Index count=std::distance(models.begin(),models.end());
    Eigen::VectorXi types(count);
    M params=M::Zero(count,8);
    const auto world=[&](const P& p) -> Vec { return xyz(p)*scale+center; };
    Eigen::Index j=0;
    for (const auto& model : models) {
        if (const auto* p=dynamic_cast<const Plane*>(model.get())) {
            types(j)=0;
            const Vec normal=unit(xyz(p->plane_normal()));
            params.row(j).head<3>()=normal;
            params(j,3)=scale*(p->d()/xyz(p->plane_normal()).stableNorm())-normal.dot(center);
        } else if (const auto* s=dynamic_cast<const Sphere*>(model.get())) {
            types(j)=1;
            params.row(j).head<3>()=world(s->center());
            params(j,3)=s->radius()*scale;
            if (!(params(j,3)>0)) throw std::runtime_error("CGAL sphere has invalid radius");
        } else if (const auto* c=dynamic_cast<const Cylinder*>(model.get())) {
            types(j)=2;
            params.row(j).head<3>()=world(c->axis().point(0));
            params.row(j).segment<3>(3)=unit(xyz(c->axis().to_vector()));
            params(j,6)=c->radius()*scale;
            if (!(params(j,6)>0)) throw std::runtime_error("CGAL cylinder has invalid radius");
        } else if (const auto* c=dynamic_cast<const Cone*>(model.get())) {
            types(j)=3;
            params.row(j).head<3>()=world(c->apex());
            params.row(j).segment<3>(3)=unit(xyz(c->axis()));
            params(j,6)=c->angle();
            if (!(params(j,6)>0 && params(j,6)<CGAL_PI/2))
                throw std::runtime_error("CGAL cone has invalid opening half-angle");
        } else if (const auto* t=dynamic_cast<const Torus*>(model.get())) {
            types(j)=4;
            params.row(j).head<3>()=world(t->center());
            params.row(j).segment<3>(3)=unit(xyz(t->axis()));
            params(j,6)=t->major_radius()*scale;
            params(j,7)=t->minor_radius()*scale;
            if (!(params(j,6)>0 && params(j,7)>0))
                throw std::runtime_error("CGAL torus has invalid radii");
        } else {
            throw std::runtime_error("CGAL returned an unknown primitive type");
        }
        for (const auto id : model->indices_of_assigned_points()) {
            if (id>=data.size() || labels(data[id].row)!=-1)
                throw std::runtime_error("CGAL returned an invalid or duplicate original point index");
            labels(data[id].row)=static_cast<int>(j);
        }
        ++j;
    }
    if (!params.allFinite())
        throw std::runtime_error("Primitive parameters exceed the float64 range");
    return std::make_tuple(std::move(labels),std::move(types),std::move(params));
}
}

NB_MODULE(_shape_ransac,m)
{
#ifdef CGAL_HAS_THREADS
    m.def("detect",&detect,nb::call_guard<nb::gil_scoped_release>());
#else
    m.def("detect",&detect);
#endif
}
