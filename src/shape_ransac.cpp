// CGAL Efficient RANSAC 拟合五类基元，并保留原始点云行号。
#include "compas.h"
#include <CGAL/Shape_detection/Efficient_RANSAC.h>
#include <CGAL/Fuzzy_sphere.h>
#include <CGAL/Kd_tree.h>
#include <CGAL/Random.h>
#include <CGAL/Search_traits_3.h>
#include <array>
#include <atomic>
#include <memory>
#include <mutex>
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
    explicit SeedScope(const CGAL::Random& state) { rng_=state; }
    explicit SeedScope(std::uint32_t seed) : SeedScope(CGAL::Random(seed)) {}
    ~SeedScope() { rng_=old_; }
};

Vec unit(Vec direction)
{
    const double length=direction.stableNorm();
    if (!std::isfinite(length) || length==0)
        throw std::runtime_error("CGAL returned an invalid primitive direction");
    return direction/length;
}

constexpr Eigen::Index max_distance_entries=8'000'000;
using Result=std::tuple<Eigen::VectorXi,Eigen::VectorXi,M,M>;

class Cancelled : public std::runtime_error {
public:
    Cancelled() : std::runtime_error("RANSAC detection cancelled") {}
};

class Stop_token {
    std::atomic<bool> requested_{false},active_{false};
    std::atomic<double> fraction_{0.};
    std::atomic<std::size_t> checkpoints_{0};
public:
    void request() noexcept {requested_.store(true);}
    bool requested() const noexcept {return requested_.load();}
    void begin() {
        bool idle=false;
        if (!active_.compare_exchange_strong(idle,true))
            throw std::invalid_argument("A RANSAC cancellation token can control only one active detection");
        fraction_.store(0.);
        checkpoints_.store(0);
    }
    void end() noexcept {active_.store(false);}
    bool progress(double assigned) noexcept {
        fraction_.store(assigned);
        checkpoints_.fetch_add(1);
        return !requested();
    }
    auto status() const noexcept {
        return std::make_tuple(requested(),active_.load(),fraction_.load(),checkpoints_.load());
    }
};

class Stop_scope {
    Stop_token* token_;
public:
    explicit Stop_scope(Stop_token* token) : token_(token) {if (token_) token_->begin();}
    ~Stop_scope() {if (token_) token_->end();}
    void check() const {if (token_ && token_->requested()) throw Cancelled();}
    bool run(Engine& engine,const Engine::Parameters& options) const {
        check();
        if (!token_) return engine.detect(options);
        const auto callback=[token=token_](double assigned) noexcept {return token->progress(assigned);};
        // Never throw through native detect() while it owns raw candidates.
        return engine.detect(options,callback);
    }
};

struct Normalized {
    Eigen::Index count=0;
    Vec center=Vec::Zero();
    double scale=0.;
    Samples data;
};

Normalized normalize(Rows points,Rows normals)
{
    Normalized out;
    out.count=points.rows();
    if (points.cols()!=3 || normals.cols()!=3 || normals.rows()!=out.count
        || out.count>(std::numeric_limits<int>::max)() || !points.allFinite() || !normals.allFinite())
        throw std::invalid_argument("Expected finite Nx3 points and normals");
    for (Eigen::Index i=0;i<out.count;++i)
        if (normals.row(i).cwiseAbs().maxCoeff()==0)
            throw std::invalid_argument("Input normals must be nonzero");
    if (!out.count) return out;

    const Vec lo=points.colwise().minCoeff(), hi=points.colwise().maxCoeff(), span=hi-lo;
    out.scale=span.maxCoeff();
    if (!span.allFinite() || (out.scale==0 && out.count>1))
        throw std::invalid_argument("Point extent is unusable at float64 precision");
    if (out.scale==0.) return out;
    out.center=lo+span/2;
    out.data.reserve(out.count);
    std::set<std::array<double,3>> seen;
    for (Eigen::Index i=0;i<out.count;++i) {
        const Vec p=(points.row(i).transpose()-out.center)/out.scale;
        const Vec raw=normals.row(i);
        const Vec v=(raw/raw.cwiseAbs().maxCoeff()).normalized();
        if (!seen.emplace(std::array<double,3>{p.x(),p.y(),p.z()}).second)
            throw std::invalid_argument("Input positions must be distinct at a common scale");
        out.data.push_back({P(p.x(),p.y(),p.z()),V(v.x(),v.y(),v.z()),static_cast<int>(i)});
    }
    return out;
}

void check_options(int mask,int minimum,double epsilon,double cluster,double angle,double probability,Rows queries)
{
    if (queries.cols()!=3 || queries.rows()>max_distance_entries || !queries.allFinite())
        throw std::invalid_argument("Expected finite Nx3 RANSAC distance queries within capacity");
    if (mask<1 || mask>31 || minimum<10
        || !std::isfinite(epsilon) || epsilon<=0 || !std::isfinite(cluster) || cluster<=0
        || !std::isfinite(angle) || angle<0 || angle>90
        || !std::isfinite(probability) || probability<=0 || probability>=1)
        throw std::invalid_argument("Invalid RANSAC method, minimum count, tolerances or probability");
}

Engine::Parameters make_options(int minimum,double epsilon,double cluster,double angle,double probability,double scale)
{
    Engine::Parameters options;
    options.epsilon=epsilon/scale;
    options.cluster_epsilon=cluster/scale;
    const double eps2=9*options.epsilon*options.epsilon;
    const double cluster2=options.cluster_epsilon*options.cluster_epsilon;
    if (!(eps2>0 && cluster2>0) || !std::isfinite(eps2) || !std::isfinite(cluster2))
        throw std::invalid_argument("RANSAC tolerances are not usable at the point cloud scale");
    options.min_points=static_cast<std::size_t>(minimum);
    options.probability=probability;
    options.normal_threshold=angle==90 ? 0. : std::cos(angle*CGAL_PI/180.);
    return options;
}

struct Round {
    // Engine holds iterators into its reordered private data. Destroy
    // it before releasing the storage, never move the Round itself.
    Samples data;
    Engine detector;

    Round(Samples points,int mask) : data(std::move(points)) {
        detector.set_input(data);
        if (mask&1) detector.add_shape_factory<SpatialShape<Plane>>();
        if (mask&2) detector.add_shape_factory<SpatialShape<Sphere>>();
        if (mask&4) detector.add_shape_factory<SpatialShape<Cylinder>>();
        if (mask&8) detector.add_shape_factory<SpatialShape<Cone>>();
        if (mask&16) detector.add_shape_factory<SpatialShape<Torus>>();
    }
};

Result empty_result(Eigen::Index count,Eigen::Index query_count)
{
    return {Eigen::VectorXi::Constant(count,-1),Eigen::VectorXi(0),M(0,8),M(query_count,0)};
}

Result unpack(Round& round,const Normalized& input,Rows queries)
{
    const auto& data=round.data;
    const double scale=input.scale;
    const auto& center=input.center;
    Eigen::VectorXi labels=Eigen::VectorXi::Constant(input.count,-1);
    const auto models=round.detector.shapes();
    const Eigen::Index count=std::distance(models.begin(),models.end());
    if (count && queries.rows()>max_distance_entries/count)
        throw std::invalid_argument("RANSAC query/model distance matrix exceeds capacity");
    M distances(queries.rows(),count);
    std::vector<P> native_queries;
    native_queries.reserve(queries.rows());
    for (Eigen::Index i=0;i<queries.rows();++i) {
        const Vec q=(queries.row(i).transpose()-center)/scale;
        if (!q.allFinite() || q.cwiseAbs().maxCoeff()>1e140)
            throw std::invalid_argument("RANSAC query is outside the usable normalized coordinate range");
        native_queries.emplace_back(q.x(),q.y(),q.z());
    }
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
        for (Eigen::Index i=0;i<queries.rows();++i) {
            const double squared=CGAL::to_double(model->squared_distance(native_queries[i]));
            const long double world_squared=static_cast<long double>(squared)*scale*scale;
            if (squared<0. || !std::isfinite(world_squared) ||
                world_squared>(std::numeric_limits<double>::max)())
                throw std::runtime_error("CGAL returned a squared distance outside the float64 range");
            distances(i,j)=static_cast<double>(world_squared);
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
    return std::make_tuple(std::move(labels),std::move(types),std::move(params),std::move(distances));
}

Result run_detection(Rows points,Rows normals,int mask,int min_points,double epsilon,double cluster,
                     double normal_angle,double probability,std::uint32_t seed,Rows queries,Stop_token* token=nullptr)
{
    Stop_scope stop(token);
    stop.check();
    check_options(mask,min_points,epsilon,cluster,normal_angle,probability,queries);
    auto input=normalize(points,normals);
    stop.check();
    if (input.count<min_points)
        return empty_result(input.count,queries.rows());

    const auto options=make_options(min_points,epsilon,cluster,normal_angle,probability,input.scale);
    Round round(std::move(input.data),mask);
    SeedScope random(seed);
    // 保留原来的固定深度预处理。把正 cluster 传给 octree 构造
    // 可能将子集上的负 log2 转为无符号深度。
    stop.check();
    if (!round.detector.preprocess()) throw std::runtime_error("CGAL Efficient RANSAC preprocessing failed");
    if (!stop.run(round.detector,options)) {
        stop.check();
        throw std::runtime_error("CGAL Efficient RANSAC did not complete");
    }
    stop.check();
    return unpack(round,input,queries);
}

auto detect(Rows p,Rows n,int mask,int min_points,double epsilon,double cluster,
            double angle,double probability,std::uint32_t seed)
{
    auto [labels,types,params,unused]=run_detection(p,n,mask,min_points,epsilon,cluster,angle,probability,seed,M(0,3));
    return std::make_tuple(std::move(labels),std::move(types),std::move(params));
}

Result detect_with_queries(Rows p,Rows n,int mask,int min_points,double epsilon,double cluster,
                           double angle,double probability,std::uint32_t seed,Rows queries)
{
    return run_detection(p,n,mask,min_points,epsilon,cluster,angle,probability,seed,queries);
}

class Prepared_ransac {
    Normalized original_;
    std::unique_ptr<Round> round_;
    CGAL::Random after_preprocess_{0};
    const std::uint32_t seed_;
    const int mask_;
    std::size_t builds_=0,completed_=0;
    std::mutex mutex_;

    void prepare()
    {
        auto candidate=std::make_unique<Round>(original_.data,mask_);
        SeedScope random(seed_);
        if (!candidate->detector.preprocess()) throw std::runtime_error("CGAL Efficient RANSAC preprocessing failed");
        after_preprocess_=CGAL::get_default_random();
        round_=std::move(candidate);
        ++builds_;
    }

public:
    Prepared_ransac(Rows points,Rows normals,int mask,std::uint32_t seed) : seed_(seed),mask_(mask)
    {
        if (mask<1 || mask>31 || points.rows()>250000)
            throw std::invalid_argument("Expected supported shapes and at most 250000 prepared points");
        original_=normalize(points,normals);
    }

    Result detect(int minimum,double epsilon,double cluster,double angle,double probability,Rows queries,Stop_token* token)
    {
        Stop_scope stop(token);
        std::lock_guard guard(mutex_);
        stop.check();
        check_options(mask_,minimum,epsilon,cluster,angle,probability,queries);
        if (original_.count<minimum)
            return empty_result(original_.count,queries.rows());
        const auto options=make_options(minimum,epsilon,cluster,angle,probability,original_.scale);
        if (!round_) prepare();
        stop.check();
        // Replaying the post-preprocessing state preserves the original
        // one-shot seed behavior and lets different tolerances reuse octrees.
        SeedScope random(after_preprocess_);
        bool completed=false;
        try {
            completed=stop.run(round_->detector,options);
        } catch (...) {
            round_.reset();
            throw;
        }
        if (!completed) {
            // Native cancellation destroys octrees/factories. Never reuse
            // an interrupted Engine; preserve only the original sample copy.
            round_.reset();
            stop.check();
            throw std::runtime_error("CGAL Efficient RANSAC did not complete");
        }
        stop.check();
        auto answer=unpack(*round_,original_,queries);
        ++completed_;
        return answer;
    }

    auto diagnostics() {
        std::lock_guard guard(mutex_);
        return std::make_tuple(static_cast<bool>(round_),builds_,completed_,original_.count);
    }
};
}

NB_MODULE(_shape_ransac,m)
{
    nb::exception<Cancelled>(m,"Cancelled");
    nb::class_<Stop_token>(m,"StopToken")
        .def(nb::init<>())
        .def("request",&Stop_token::request)
        .def("status",&Stop_token::status);
#ifdef CGAL_HAS_THREADS
    m.attr("threaded_cancellation")=true;
    m.def("detect",&detect,nb::call_guard<nb::gil_scoped_release>());
    m.def("detect_with_queries",&detect_with_queries,nb::call_guard<nb::gil_scoped_release>());
    m.def("detect_controlled",&run_detection,nb::call_guard<nb::gil_scoped_release>());
    nb::class_<Prepared_ransac>(m,"Prepared")
        .def(nb::init<Rows,Rows,int,std::uint32_t>(),nb::call_guard<nb::gil_scoped_release>())
        .def("detect",&Prepared_ransac::detect,"minimum"_a,"epsilon"_a,"cluster"_a,"angle"_a,"probability"_a,
            "queries"_a,"stop"_a.none(),nb::call_guard<nb::gil_scoped_release>())
        .def("diagnostics",&Prepared_ransac::diagnostics,nb::call_guard<nb::gil_scoped_release>());
#else
    m.attr("threaded_cancellation")=false;
    m.def("detect",&detect);
    m.def("detect_with_queries",&detect_with_queries);
    m.def("detect_controlled",&run_detection);
    nb::class_<Prepared_ransac>(m,"Prepared")
        .def(nb::init<Rows,Rows,int,std::uint32_t>())
        .def("detect",&Prepared_ransac::detect,"minimum"_a,"epsilon"_a,"cluster"_a,"angle"_a,"probability"_a,
            "queries"_a,"stop"_a.none())
        .def("diagnostics",&Prepared_ransac::diagnostics);
#endif
}
