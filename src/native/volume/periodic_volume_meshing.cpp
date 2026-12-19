// CGAL 周期体网格：保留原标量入口，支持长方体、多标签域函数与采样尺寸场。
#include <CGAL/Periodic_3_mesh_3/config.h>
#include "compas.h"
#include <CGAL/Labeled_mesh_domain_3.h>
#include <CGAL/Mesh_complex_3_in_triangulation_3.h>
#include <CGAL/Mesh_criteria_3.h>
#include <CGAL/Periodic_3_mesh_triangulation_3.h>
#include <CGAL/make_periodic_3_mesh_3.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>

namespace {
using K = compas::Kernel;
using Domain = CGAL::Labeled_mesh_domain_3<K>;
using Tr = CGAL::Periodic_3_mesh_triangulation_3<Domain>::type;
using Complex = CGAL::Mesh_complex_3_in_triangulation_3<Tr>;
using Criteria = CGAL::Mesh_criteria_3<Tr>;
using V = compas::RowMatrixXd;
using I = compas::RowMatrixXi;
using P = K::Point_3;
using Vec = std::array<double,3>;
namespace params=CGAL::parameters;
constexpr int index_limit=(std::numeric_limits<int>::max)();

struct Period {
    Vec lo{},hi{},span{},native{};
    double scale=0.;
    explicit Period(const V& box) {
        if (box.rows()!=2 || box.cols()!=3 || !box.allFinite())
            throw std::invalid_argument("Expected a finite (2,3) periodic box");
        for (int j=0;j<3;++j) {
            lo[j]=box(0,j); hi[j]=box(1,j); span[j]=hi[j]-lo[j];
            if (!(span[j]>0.) || !std::isfinite(span[j]) || !std::isfinite(hi[j]+span[j]))
                throw std::invalid_argument("Expected positive representable spans in the periodic box");
            scale=(std::max)(scale,span[j]);
        }
        for (int j=0;j<3;++j) {
            native[j]=span[j]/scale;
            if (!(native[j]>0.) || !std::isfinite(1./native[j]))
                throw std::invalid_argument("Periodic box aspect ratio is not representable");
        }
    }
    K::Iso_cuboid_3 cuboid() const {
        return {0.,0.,0.,native[0],native[1],native[2]};
    }
    Vec fractions(const P& p) const {
        const Vec point{p.x(),p.y(),p.z()};
        Vec result{};
        for (int j=0;j<3;++j) {
            const double fraction=point[j]/native[j];
            if (!std::isfinite(fraction)) throw std::runtime_error("Nonfinite periodic query coordinate");
            result[j]=fraction-std::floor(fraction);
        }
        return result;
    }
    Vec canonical_world(const P& p) const {
        const auto f=fractions(p);
        Vec result{};
        for (int j=0;j<3;++j) {
            result[j]=std::fma(f[j],span[j],lo[j]);
            if (result[j]>=hi[j]) result[j]=lo[j]; // 回调在半开周期内查询；上端同下端。
        }
        return result;
    }
    void check_initial_budget(int budget) const {
        // 原生 dummy 生成早于 Mesh_3 的预算回调；在大长宽比时尤其重要。
        // 6.2.1 非实验默认在最短轴 6 步，中轴按同一步长，长轴按最短轴的
        // 1/8 步并补成偶数；先比较浮点步数，避免进入原生 int 转换溢出。
        auto sides=native;
        std::sort(sides.begin(),sides.end());
        const double mid=std::floor(sides[1]/(sides[0]/6.));
        const double last=std::floor(sides[2]/(sides[0]/8.));
        if (!std::isfinite(mid) || !std::isfinite(last) || mid>budget || last>budget ||
            6.*mid*(last+std::fmod(last,2.))>budget)
            throw std::runtime_error("Periodic Mesh_3: initial periodic vertices exceed the vertex budget");
    }
};

class Grid {
    V data_;
    std::array<int,3> n_;
public:
    Grid(const V& data,int ny,int nz) : data_(data), n_{0,ny,nz} {
        if (data.rows()<4 || data.rows()>index_limit || ny<4 || nz<4 || !data.allFinite() ||
            data.cols()!=static_cast<Eigen::Index>(ny)*nz)
            throw std::invalid_argument("Expected a finite periodic grid with at least four samples per axis");
        n_[0]=static_cast<int>(data.rows());
    }
    double minimum() const { return data_.minCoeff(); }
    double maximum() const { return data_.maxCoeff(); }
    double interpolate(const Vec& u) const {
        std::array<int,3> lo{},hi{};
        Vec t{};
        for (int j=0;j<3;++j) {
            const double position=u[j]*n_[j];
            const int cell=static_cast<int>(std::floor(position));
            lo[j]=cell<n_[j]?cell:0;
            hi[j]=(lo[j]+1)%n_[j];
            t[j]=position-cell;
        }
        const auto at=[&](int i,int j,int k) { return data_(i,static_cast<Eigen::Index>(j)*n_[2]+k); };
        const auto row=[&](int i,int j) { return std::lerp(at(i,j,lo[2]),at(i,j,hi[2]),t[2]); };
        const auto slab=[&](int i) { return std::lerp(row(i,lo[1]),row(i,hi[1]),t[1]); };
        return std::lerp(slab(lo[0]),slab(hi[0]),t[0]);
    }
};

class Size_field {
    double value_=0.;
    std::optional<Grid> grid_;
public:
    explicit Size_field(double value):value_(value) {}
    Size_field(const V& data,int ny,int nz):grid_(std::in_place,data,ny,nz) {}
    bool sampled() const { return grid_.has_value(); }
    double minimum() const { return grid_?grid_->minimum():value_; }
    double maximum() const { return grid_?grid_->maximum():value_; }
    double evaluate(const Period& period,const P& point) const {
        return (grid_?grid_->interpolate(period.fractions(point)):value_)/period.scale;
    }
};

struct Local_size {
    const Size_field& field;
    const Period& period;
    double operator()(const P& p,int,const Domain::Index&) const {
        return field.evaluate(period,p);
    }
};

class Domain_model {
    std::optional<Grid> grid_;
    nb::object callback_;
    double level_;
    int upper_material_;
    std::set<int> labels_;
public:
    Domain_model(const V& data,int ny,int nz,double level,bool both,nb::object callback,
                 const Eigen::VectorXi& labels)
       : callback_(std::move(callback)),level_(level),upper_material_(both?2:0) {
        if (callback_.is_none()) {
            grid_.emplace(data,ny,nz);
            if (!std::isfinite(level) || !(grid_->minimum()<level && level<grid_->maximum()))
                throw std::invalid_argument("Expected level strictly within the finite periodic grid range");
            labels_.insert(1);
            if (both) labels_.insert(2);
        } else {
            if (!PyCallable_Check(callback_.ptr()) || labels.size()==0 ||
                (labels.array()<=0).any())
                throw std::invalid_argument("Expected a periodic domain function with positive material labels");
            labels_.insert(labels.begin(),labels.end());
        }
    }
    const std::set<int>& labels() const { return labels_; }
    bool has_callback() const { return !grid_.has_value(); }
    int evaluate(const Period& box,const P& point) const {
        if (grid_) return grid_->interpolate(box.fractions(point))<level_?1:upper_material_;
        const auto q=box.canonical_world(point);
        nb::gil_scoped_acquire acquire;
        const auto result=callback_(nb::make_tuple(q[0],q[1],q[2]));
        if (PyBool_Check(result.ptr()) || !PyLong_Check(result.ptr()))
            throw std::invalid_argument("Periodic domain function must return an integer material label");
        const int label=nb::cast<int>(result);
        if (label!=0 && !labels_.contains(label))
            throw std::invalid_argument("Periodic domain function returned an undeclared material label");
        return label;
    }
};

void check_criteria(const Period& period,const Size_field& cell,const Size_field& facet,
                    double distance,double angle,double ratio,int budget) {
    const auto size_ok=[&](double x) {
        const double s=x/period.scale;
        return std::isfinite(s) && s>=1e-8 && s<=1.;
    };
    if (!size_ok(cell.minimum()) || !size_ok(cell.maximum()) ||
        !size_ok(facet.minimum()) || !size_ok(facet.maximum()) || !size_ok(distance) ||
        !std::isfinite(angle) || angle<=0. || angle>30. ||
        !std::isfinite(ratio) || ratio<2. || budget<64)
        throw std::invalid_argument("Invalid periodic Mesh_3 criteria or vertex budget");
}

Criteria build_criteria(const Period& period,const Size_field& cell,const Size_field& facet,
                        double distance,double angle,double ratio) {
    // 6.2.1 的 facet_distance 参数包装器保存 const 引用，直到 Criteria
    // 构造才消耗；绝不能把 distance/period.scale 临时值存进已完成的参数链。
    const double native_distance=distance/period.scale;
    const auto base=params::facet_angle(angle).facet_distance(native_distance).cell_radius_edge_ratio(ratio);
    if (!cell.sampled() && !facet.sampled()) {
        const double native_cell=cell.minimum()/period.scale,native_facet=facet.minimum()/period.scale;
        return Criteria(base.facet_size(native_facet).cell_size(native_cell));
    }
    const Local_size native_cell{cell,period},native_facet{facet,period};
    return Criteria(base.facet_size(native_facet).cell_size(native_cell));
}

auto export_mesh(const Complex& mesh,const Period& box,const std::set<int>& expected,int budget) {
    const auto& tr=mesh.triangulation();
    const auto nv=tr.number_of_vertices(), nt=mesh.number_of_cells_in_complex(), nf=mesh.number_of_facets_in_complex();
    if (!tr.is_1_cover() || nv==0 || nt==0 || nf==0)
        throw std::runtime_error("Periodic Mesh_3 returned no valid one-cover volume/surface");
    if ((std::max)({nv,nt,nf})>static_cast<std::size_t>(index_limit) || nv>static_cast<std::size_t>(budget))
        throw std::runtime_error("Periodic Mesh_3 exceeded the vertex budget or int32 output capacity");
    std::map<Tr::Vertex_handle,int> ids;
    V v(nv,3);
    I t(nt,4),t_off(nt,12),f(nf,3),f_off(nf,9),patches(nf,2);
    Eigen::VectorXi materials(nt);
    int row=0;
    for (Tr::Vertex_handle a:tr.finite_vertex_handles()) {
        const auto p=a->point().point();
        for (int j=0;j<3;++j) {
            const double native=p[j], world=std::fma(native,box.scale,box.lo[j]);
            if (!(native>=0. && native<box.native[j] && world>=box.lo[j] && world<box.hi[j]))
                throw std::runtime_error("Periodic Mesh_3 produced vertices outside the half-open canonical box");
            v(row,j)=world;
        }
        ids.emplace(a,row++);
    }
    const auto fill=[&](Tr::Cell_handle cell,const auto& corners,I& indices,I& offsets,int r) {
        for (std::size_t k=0;k<corners.size();++k) {
            const int j=corners[k];
            const auto off=tr.get_offset(cell,j);
            if (off.x()<0 || off.x()>1 || off.y()<0 || off.y()>1 || off.z()<0 || off.z()>1)
                throw std::runtime_error("Periodic Mesh_3 returned invalid one-cover offsets");
            indices(r,k)=ids.at(cell->vertex(j));
            offsets(r,3*k)=off.x(); offsets(r,3*k+1)=off.y(); offsets(r,3*k+2)=off.z();
        }
    };
    const auto location=[&](Tr::Cell_handle c,int j) {
        const int r=ids.at(c->vertex(j));
        const auto o=tr.get_offset(c,j);
        return P(v(r,0)+o.x()*box.span[0],v(r,1)+o.y()*box.span[1],v(r,2)+o.z()*box.span[2]);
    };

    row=0;
    std::set<int> labels;
    for (Tr::Cell_handle c:mesh.cells_in_complex()) {
        const int material=mesh.subdomain_index(c);
        if (!expected.contains(material) || row>=t.rows())
            throw std::runtime_error("Periodic Mesh_3 produced invalid material labels or volume counts");
        const auto side=CGAL::orientation(location(c,0),location(c,1),location(c,2),location(c,3));
        if (side==CGAL::COPLANAR)
            throw std::runtime_error("Periodic tetrahedron is degenerate after applying offsets");
        std::array<int,4> corner{0,1,2,3};
        if (side==CGAL::NEGATIVE) std::swap(corner[0],corner[1]);
        fill(c,corner,t,t_off,row);
        materials(row++)=material;
        labels.insert(material);
    }
    if (labels!=expected || row!=t.rows())
        throw std::runtime_error("Periodic Mesh_3 did not recover each requested material region");

    row=0;
    for (auto facet:mesh.facets_in_complex()) {
        const auto patch=mesh.surface_patch_index(facet);
        const int a=mesh.subdomain_index(facet.first);
        const int b=mesh.subdomain_index(facet.first->neighbor(facet.second));
        const int left=(a==0 || b==0)?(std::max)(a,b):(std::min)(a,b);
        const int right=a==left?b:a;
        if (a==b || !expected.contains(left) || (right!=0 && !expected.contains(right)) ||
            patch!=std::pair{(std::min)(a,b),(std::max)(a,b)} || row>=f.rows())
            throw std::runtime_error("Periodic interface does not separate the expected material regions");
        if (a!=left) facet=tr.mirror_facet(facet);
        std::array<int,3> corner{};
        for (int j=0,k=0;j<4;++j) if (j!=facet.second) corner[k++]=j;
        const auto c=facet.first;
        const auto side=CGAL::orientation(location(c,corner[0]),location(c,corner[1]),
                                         location(c,corner[2]),location(c,facet.second));
        if (side==CGAL::COPLANAR)
            throw std::runtime_error("Periodic interface facet collapses after applying offsets");
        if (side==CGAL::POSITIVE) std::swap(corner[0],corner[1]);
        fill(c,corner,f,f_off,row);
        patches.row(row++)<<left,right;
    }
    if (row!=f.rows()) throw std::runtime_error("Periodic Mesh_3 interface output count is inconsistent");
    return std::make_tuple(std::move(v),std::move(t),std::move(t_off),std::move(materials),
                           std::move(f),std::move(f_off),std::move(patches));
}

void clear_scratch_offsets(Complex& mesh) {
    // 一覆盖复制会复制顶点的 offset_flag，却不会复制待清理句柄表。
    // 仅清查询/投影遗留的 scratch；三角剖分的单元永久周期偏移不变。
    auto& tr=mesh.triangulation();
    tr.clear_v_offsets();
    for (auto v:tr.finite_vertex_handles()) v->clear_offset();
}

// 检查所有相邻单元的界面，而非只检查已经列入输出面的子集。
void check_interfaces(const Complex& mesh) {
    const auto& tr=mesh.triangulation();
    if (!tr.is_1_cover()) throw std::runtime_error("Periodic mesh must retain a one-cover triangulation");
    for (const auto& f:tr.finite_facets()) {
        const auto a=mesh.subdomain_index(f.first);
        const auto b=mesh.subdomain_index(f.first->neighbor(f.second));
        if (mesh.is_in_complex(f)!=(a!=b))
            throw std::runtime_error("Periodic mesh has a missing or spurious material interface");
    }
}

std::string optimization_status(CGAL::Mesh_optimization_return_code code) {
    switch (code) {
        case CGAL::BOUND_REACHED: return "bound_reached";
        case CGAL::TIME_LIMIT_REACHED: return "time_limit_reached";
        case CGAL::CANT_IMPROVE_ANYMORE: return "cannot_improve";
        case CGAL::CONVERGENCE_REACHED: return "converged";
        case CGAL::MAX_ITERATION_NUMBER_REACHED: return "iteration_limit_reached";
        case CGAL::ALL_VERTICES_FROZEN: return "all_vertices_frozen";
        default: throw std::runtime_error("CGAL periodic optimizer failed");
    }
}

class Periodic_mesher {
    Period period_;
    Domain_model model_;
    unsigned seed_;
    std::unique_ptr<Complex> mesh_;
    int stored_budget_=0;
    double stored_relative_error_=1e-5;
    std::mutex mutex_;

    // 原生初始点采样遇到没有可辨界面的常值回调可一直重试。
    // 快速否定没有可辨区域的输入，不为回调构造假标量场或替代原生采样。
    void check_domain_callback() const {
        if (!model_.has_callback()) return;
        std::optional<int> first;
        constexpr int n=16;
        for (int i=0;i<n;++i)
            for (int j=0;j<n;++j)
                for (int k=0;k<n;++k) {
                    const int label=model_.evaluate(period_,P(period_.native[0]*(i+.5)/n,
                        period_.native[1]*(j+.5)/n,period_.native[2]*(k+.5)/n));
                    if (!first) first=label;
                    else if (*first!=label) return;
                }
        throw std::invalid_argument("Periodic domain function has no resolvable material interface");
    }

    std::unique_ptr<Complex> copy_for_edit(int budget) {
        if (!mesh_) throw std::runtime_error("Generate a periodic mesh before editing it");
        if (!mesh_->triangulation().is_1_cover())
            throw std::runtime_error("Stored periodic mesh is not a one-cover triangulation");
        if (mesh_->triangulation().number_of_vertices()>static_cast<std::size_t>(budget))
            throw std::runtime_error("Stored periodic mesh already exceeds the vertex budget");
        auto candidate=std::make_unique<Complex>(*mesh_);
        // 保证复本也不带 6.2.1 没有同步的 conflict 查询偏移。
        clear_scratch_offsets(*candidate);
        if (!candidate->triangulation().is_valid())
            throw std::runtime_error("Stored periodic regular triangulation failed native validation");
        return candidate;
    }

    auto run(const Size_field& cell,const Size_field& facet,double distance,double angle,
             double ratio,int budget,bool refine_existing) {
        std::unique_lock lock(mutex_,std::try_to_lock);
        if (!lock.owns_lock()) throw std::runtime_error("Periodic mesher is already running");
        nb::gil_scoped_release release;
        check_criteria(period_,cell,facet,distance,angle,ratio,budget);
        if (!refine_existing) {
            period_.check_initial_budget(budget);
            check_domain_callback();
        }
        CGAL::Random rng(seed_);
        const double relative_error=(std::min)(1e-5,distance/period_.scale*.01);
        std::size_t queries=0;
        const auto max_queries=(std::max)(std::size_t(100000),std::size_t(budget)*128);
        const Domain domain([&](const P& p){
            if (model_.has_callback() && ++queries>max_queries)
                throw std::runtime_error("Periodic domain function exceeded the native query budget");
            return model_.evaluate(period_,p);
        },period_.cuboid(),params::relative_error_bound(relative_error).p_rng(&rng));
        const auto criteria=build_criteria(period_,cell,facet,distance,angle,ratio);
        CGAL::Mesh_error_code error=CGAL::CGAL_MESH_3_NO_ERROR;
        const auto options=params::mesh_3_options(params::maximal_number_of_vertices(std::size_t(budget))
                                  .pointer_to_error_code(&error));
        std::unique_ptr<Complex> candidate;
        const auto settings=params::no_perturb().no_exude().mesh_options(options.v);
        if (refine_existing) {
            candidate=copy_for_edit(budget);
            // 不重建初始点或去权重：在原生一覆盖复形上执行真正的续细化。
            CGAL::refine_periodic_3_mesh_3(*candidate,domain,criteria,settings.do_reset_c3t3(false));
        } else {
            candidate.reset(new Complex(CGAL::make_periodic_3_mesh_3<Complex>(domain,criteria,settings)));
        }
        if (error!=CGAL::CGAL_MESH_3_NO_ERROR)
            throw std::runtime_error("Periodic Mesh_3: "+CGAL::mesh_error_string(error));
        auto result=export_mesh(*candidate,period_,model_.labels(),budget);
        if (refine_existing) check_interfaces(*candidate);
        clear_scratch_offsets(*candidate);
        mesh_=std::move(candidate);
        stored_budget_=budget;
        stored_relative_error_=relative_error;
        return result;
    }
public:
    Periodic_mesher(const V& grid,int ny,int nz,double level,bool both,const V& box,
                    nb::object callback,const Eigen::VectorXi& labels,unsigned seed)
        : period_(box),model_(grid,ny,nz,level,both,std::move(callback),labels),seed_(seed) {}

    auto generate(const Size_field& cell,const Size_field& facet,double distance,double angle,
                  double ratio,int budget) {
        return run(cell,facet,distance,angle,ratio,budget,false);
    }

    auto refine(const Size_field& cell,const Size_field& facet,double distance,double angle,
                double ratio,int budget) {
        return run(cell,facet,distance,angle,ratio,budget,true);
    }

    auto get_mesh() {
        std::unique_lock lock(mutex_,std::try_to_lock);
        if (!lock.owns_lock()) throw std::runtime_error("Periodic mesher is already running");
        if (!mesh_) throw std::runtime_error("Generate a periodic mesh before requesting it");
        nb::gil_scoped_release release;
        return export_mesh(*mesh_,period_,model_.labels(),stored_budget_);
    }

    auto optimize(const std::string& method,int iterations,double time_limit,double sliver_bound,int budget) {
        std::unique_lock lock(mutex_,std::try_to_lock);
        if (!lock.owns_lock()) throw std::runtime_error("Periodic mesher is already running");
        if (method!="lloyd" && method!="odt" && method!="perturb" && method!="exude")
            throw std::invalid_argument("Unknown periodic mesh optimizer");
        if (iterations<1 || !std::isfinite(time_limit) || time_limit<0. ||
            !std::isfinite(sliver_bound) || sliver_bound<0. || sliver_bound>=180. ||
            (budget!=0 && budget<64))
            throw std::invalid_argument("Invalid periodic optimizer limits");
        if (budget==0) budget=stored_budget_;
        nb::gil_scoped_release release;
        auto candidate=copy_for_edit(budget);
        CGAL::Random rng(seed_);
        // 与生成时相同的材料域及周期；只在候选对象上运行优化器。
        const Domain domain([this](const P& p){return model_.evaluate(period_,p);},period_.cuboid(),
                            params::relative_error_bound(stored_relative_error_).p_rng(&rng));
        CGAL::Mesh_optimization_return_code code;
        if (method=="lloyd") {
            code=CGAL::lloyd_optimize_periodic_3_mesh_3(*candidate,domain,
                params::time_limit(time_limit).max_iteration_number(static_cast<std::size_t>(iterations)));
        } else if (method=="odt") {
            code=CGAL::odt_optimize_periodic_3_mesh_3(*candidate,domain,
                params::time_limit(time_limit).max_iteration_number(static_cast<std::size_t>(iterations)));
        } else if (method=="perturb") {
            code=CGAL::perturb_periodic_3_mesh_3(*candidate,domain,
                params::time_limit(time_limit).sliver_bound(sliver_bound));
        } else {
            code=CGAL::exude_periodic_3_mesh_3(*candidate,
                params::time_limit(time_limit).sliver_bound(sliver_bound));
        }
        const auto status=optimization_status(code);
        try {
            auto result=export_mesh(*candidate,period_,model_.labels(),budget);
            check_interfaces(*candidate);
            return std::make_tuple(std::move(result),status);
        } catch (const std::runtime_error& error) {
            throw std::runtime_error("Periodic "+method+" optimizer output rejected: "+error.what());
        }
        // 优化只返回快照。尤其 exude 权重不进入可继续细化的持久状态。
    }
};

auto generate_legacy(const V& grid,int ny,int nz,double level,bool both,double cell_size,double facet_size,
                     double distance,double angle,double ratio,int budget,unsigned seed) {
    V unit(2,3); unit<<0.,0.,0.,1.,1.,1.;
    Periodic_mesher mesher(grid,ny,nz,level,both,unit,nb::none(),Eigen::VectorXi{},seed);
    return mesher.generate(Size_field(cell_size),Size_field(facet_size),distance,angle,ratio,budget);
}
}

NB_MODULE(_periodic_volume_meshing,m) {
    nb::class_<Size_field>(m,"_SizeField")
        .def(nb::init<double>())
        .def(nb::init<const V&,int,int>());
    nb::class_<Periodic_mesher>(m,"_PeriodicMesher")
        .def(nb::init<const V&,int,int,double,bool,const V&,nb::object,const Eigen::VectorXi&,unsigned>(),
             "grid"_a,"ny"_a,"nz"_a,"level"_a,"mesh_both"_a,"box"_a,"label_function"_a.none(),"labels"_a,"seed"_a)
        .def("generate",&Periodic_mesher::generate)
        .def("refine",&Periodic_mesher::refine)
        .def("get_mesh",&Periodic_mesher::get_mesh)
        .def("optimize",&Periodic_mesher::optimize);
    m.def("generate",&generate_legacy);
}
