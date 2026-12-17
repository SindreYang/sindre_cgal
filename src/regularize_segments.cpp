// 原生二维线段规整：Delaunay 邻域、分组和精确二次规划。
#include "compas.h"
#include <CGAL/Exact_rational.h>
#include <CGAL/QP_functions.h>
#include <CGAL/QP_models.h>
#include <CGAL/Shape_regularization/QP_regularization.h>
#include <CGAL/Shape_regularization/regularize_segments.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <iterator>
#include <numeric>
#include <set>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {
namespace SR=CGAL::Shape_regularization;
namespace SS=CGAL::Shape_regularization::Segments;
using K=compas::Kernel;
using Point=K::Point_2;
using Segment=K::Segment_2;
using Segments=std::vector<Segment>;
using Roots=std::vector<std::vector<std::size_t>>;
using Q=CGAL::Exact_rational;
using Program=CGAL::Quadratic_program<Q>;
using Mat=compas::RowMatrixXd;
using Int=compas::RowMatrixXi;
using Rows=Eigen::Ref<const Mat>;
using IRows=Eigen::Ref<const Int>;
using Index=Eigen::VectorXi;
constexpr int int_limit=(std::numeric_limits<int>::max)();

Segments as_segments(Rows raw,bool distinct_midpoints)
{
    if (raw.cols()!=4 || raw.rows()>int_limit || !raw.allFinite()
        || (raw.size() && raw.cwiseAbs().maxCoeff()>1e60))
        throw std::invalid_argument("Expected finite Nx4 segment endpoints");
    Segments result;
    result.reserve(raw.rows());
    std::set<Point> midpoints;
    for (Eigen::Index i=0;i<raw.rows();++i) {
        const Point p(raw(i,0),raw(i,1)),q(raw(i,2),raw(i,3));
        Segment s(p,q);
        if (!(s.squared_length()>=1e-200) || !std::isfinite(s.squared_length()))
            throw std::invalid_argument("Segment length is outside usable float64 range");
        if (distinct_midpoints && !midpoints.insert(CGAL::midpoint(p,q)).second)
            throw std::invalid_argument("Delaunay input requires distinct segment midpoints");
        result.push_back(s);
    }
    return result;
}

Mat endpoints(const Segments& segments)
{
    Mat output(segments.size(),4);
    for (std::size_t i=0;i<segments.size();++i) {
        const auto& s=segments[i];
        if (!(s.squared_length()>0.))
            throw std::runtime_error("CGAL returned a degenerate segment");
        output.row(i)<<s.source().x(),s.source().y(),s.target().x(),s.target().y();
    }
    if (!output.allFinite()) throw std::runtime_error("CGAL returned non-finite segment coordinates");
    return output;
}

Roots groups_from_csr(IRows offsets,IRows ids,std::size_t count)
{
    if (offsets.cols()!=1 || !offsets.rows() || ids.cols()!=1 || offsets(0,0)!=0
        || offsets(offsets.rows()-1,0)!=ids.rows()) throw std::invalid_argument("Invalid group offsets");
    std::vector<bool> used(count);
    Roots groups;
    for (Eigen::Index i=0;i+1<offsets.rows();++i) {
        const int a=offsets(i,0),b=offsets(i+1,0);
        if (a<0 || b<a || b>ids.rows() || b-a<2)
            throw std::invalid_argument("A group must contain at least two segment IDs");
        std::vector<std::size_t> group;
        group.reserve(b-a);
        for (int j=a;j<b;++j) {
            const auto id=ids(j,0);
            if (id<0 || std::size_t(id)>=count || used[id])
                throw std::invalid_argument("Group IDs must be in range and disjoint");
            used[id]=true;
            group.push_back(static_cast<std::size_t>(id));
        }
        groups.push_back(std::move(group));
    }
    return groups;
}

std::tuple<Index,Index> csr(const Roots& groups)
{
    Index offsets(groups.size()+1);
    offsets(0)=0;
    int size=0;
    for (std::size_t i=0;i<groups.size();++i) {
        if (groups[i].size()>std::size_t(int_limit-size))
            throw std::overflow_error("Too many segment references for int32 indices");
        size+=static_cast<int>(groups[i].size());
        offsets(i+1)=size;
    }
    Index ids(size);
    int j=0;
    for (const auto& row:groups)
        for (auto id:row) {
            if (id>std::size_t(int_limit)) throw std::overflow_error("Segment ID exceeds int32 range");
            ids(j++)=static_cast<int>(id);
        }
    return {std::move(offsets),std::move(ids)};
}

// 翻译上游 OSQP 风格的双边约束为 CGAL 原生精确凸 QP，不依赖 OSQP。
class Exact_program {
    using Term=std::pair<int,double>;
    std::vector<std::vector<Term>> a_;
    std::vector<double> bounds_lo_,bounds_hi_,q_,diagonal_;
    double constant_=0.;

    static Q finite(double x)
    {
        if (!std::isfinite(x)) throw std::overflow_error("Non-finite CGAL quadratic coefficient");
        return Q(x);
    }

public:
    void resize(std::size_t n,std::size_t m)
    {
        if (n>1024 || m>3072) throw std::overflow_error("Exact regularization QP exceeds size budget");
        a_.assign(m,{});
        bounds_lo_.resize(m);
        bounds_hi_.resize(m);
        diagonal_.assign(n,0.);
        q_.assign(n,0.);
    }

    void set_P(std::size_t i,std::size_t j,double x)
    {
        if (i!=j || !(x>=0.)) throw std::runtime_error("Regularization QP Hessian must be nonnegative diagonal");
        diagonal_.at(i)=x;
    }
    void set_q(std::size_t i,double x){q_.at(i)=x;}
    void set_r(double x){constant_=x;}
    void set_A(std::size_t i,std::size_t j,double x){a_.at(i).emplace_back(int(j),x);}
    void set_l(std::size_t i,double x){bounds_lo_.at(i)=x;}
    void set_u(std::size_t i,double x){bounds_hi_.at(i)=x;}

    template<class Output>
    bool solve(Output output)
    {
        Program program(CGAL::SMALLER,false,Q(0),false,Q(0));
        for (std::size_t i=0;i<q_.size();++i) {
            program.set_d(int(i),int(i),finite(diagonal_[i]));
            program.set_c(int(i),finite(q_[i]));
        }
        program.set_c0(finite(constant_));
        int row=0;
        constexpr double sentinel=1e12; // 对应 6.2.1 SR::internal::max_value<double>()。
        for (std::size_t i=0;i<a_.size();++i) {
            const auto add=[&](double bound,double sign) {
                for (const auto& [j,x]:a_[i]) program.set_a(j,row,finite(sign*x));
                program.set_b(row++,finite(sign*bound));
            };
            if (bounds_hi_[i]<sentinel) add(bounds_hi_[i],1.);
            if (bounds_lo_[i]>-sentinel) add(bounds_lo_[i],-1.);
        }
        CGAL::Quadratic_program_options options;
        options.set_pricing_strategy(CGAL::QP_BLAND);
        auto solution=CGAL::solve_quadratic_program(program,Q(),options);
        if (!solution.is_optimal() || !solution.solves_quadratic_program(program)
            || std::distance(solution.variable_values_begin(),solution.variable_values_end())!=std::ptrdiff_t(q_.size()))
            throw std::runtime_error("CGAL did not certify an optimal regularization result");
        for (auto it=solution.variable_values_begin();it!=solution.variable_values_end();++it) {
            const double x=CGAL::to_double(*it);
            if (!std::isfinite(x)) throw std::overflow_error("CGAL QP result cannot be represented as float64");
            *output++=x;
        }
        return true;
    }
};

using Neighbors=SS::Delaunay_neighbor_query_2<K,Segments>;

template<class Model>
void native_regularize(Segments& segments,Neighbors& neighbors,Model& model,const Roots& groups,bool restricted)
{
    if (restricted)
        for (const auto& group:groups) {
            neighbors.add_group(group);
            model.add_group(group);
        }
    // 上游 build_graph_of_neighbors 断言非空；空组或无边是无操作。
    std::vector<std::size_t> adj;
    bool has_edge=false;
    for (std::size_t i=0;i<segments.size() && !has_edge;++i) {
        neighbors(i,adj);
        has_edge=!adj.empty();
    }
    if (!has_edge) return;
    Exact_program solver;
    SR::QP_regularization<K,Segments,Neighbors,Model,Exact_program> qp(segments,neighbors,model,solver);
    qp.regularize();
}

Mat regularize(Rows raw,bool angle,double bound,IRows offsets,IRows ids,bool restricted)
{
    if (!std::isfinite(bound) || bound<0. || (angle?bound>90.:bound>1e10)
        || (bound>0. && bound<1e-90) || raw.rows()>256)
        throw std::invalid_argument("Regularization limit is invalid or there are more than 256 segments");
    auto segments=as_segments(raw,bound>0.);
    const auto groups=groups_from_csr(offsets,ids,segments.size());
    if (segments.size()<2 || bound==0. || (restricted && groups.empty())) return endpoints(segments);
    Neighbors neighbors(segments);
    if (angle) {
        SS::Angle_regularization_2<K,Segments> model(segments,CGAL::parameters::maximum_angle(bound));
        native_regularize(segments,neighbors,model,groups,restricted);
    } else {
        const auto parallel=[&](const std::vector<std::size_t>& group) {
            if (group.size()<2) return;
            const auto first=segments[group.front()].to_vector();
            for (auto i:group) {
                const auto x=segments[i].to_vector();
                const double sine=(first.x()*x.y()-first.y()*x.x())/
                    std::hypot(first.x(),first.y())/std::hypot(x.x(),x.y());
                if (!std::isfinite(sine) || std::abs(sine)>1e-8)
                    throw std::invalid_argument("Offset regularization groups must be parallel");
            }
        };
        if (restricted) for (const auto& group:groups) parallel(group);
        else {
            std::vector<std::size_t> group(segments.size());
            std::iota(group.begin(),group.end(),0);
            parallel(group);
        }
        SS::Offset_regularization_2<K,Segments> model(segments,CGAL::parameters::maximum_offset(bound));
        native_regularize(segments,neighbors,model,groups,restricted);
    }
    return endpoints(segments);
}

void check_groups(int kind,double angle,double offset)
{
    if (kind<0 || kind>2 || !std::isfinite(angle) || angle<0. || angle>90.
        || !std::isfinite(offset) || offset<0. || offset>1e120)
        throw std::invalid_argument("Invalid angular grouping or offset threshold");
}

std::tuple<Index,Index> get_groups(Rows raw,int kind,double angle,double offset,bool preserve)
{
    check_groups(kind,angle,offset);
    const auto segments=as_segments(raw,false);
    Roots results;
    if (!segments.empty()) {
        const auto params=CGAL::parameters::maximum_angle(angle).maximum_offset(offset).preserve_order(preserve);
        if (kind==0) SS::parallel_groups(segments,std::back_inserter(results),params);
        else if (kind==1) SS::orthogonal_groups(segments,std::back_inserter(results),params);
        else SS::collinear_groups(segments,std::back_inserter(results),params);
    }
    return csr(results);
}

Mat get_unique(Rows raw,double angle,double offset,bool preserve)
{
    check_groups(0,angle,offset);
    const auto segments=as_segments(raw,false);
    Segments results;
    if (!segments.empty())
        SS::unique_segments(segments,std::back_inserter(results),
            CGAL::parameters::maximum_angle(angle).maximum_offset(offset).preserve_order(preserve));
    return endpoints(results);
}

std::tuple<Index,Index> get_neighbors(Rows raw,IRows offsets,IRows ids,bool restricted)
{
    const auto segments=as_segments(raw,true);
    const auto groups=groups_from_csr(offsets,ids,segments.size());
    Roots adj(segments.size());
    if (segments.size()>=2 && (!restricted || !groups.empty())) {
        Neighbors neighbors(segments);
        if (restricted) for (const auto& group:groups) neighbors.add_group(group);
        for (std::size_t i=0;i<adj.size();++i) {
            neighbors(i,adj[i]);
            std::sort(adj[i].begin(),adj[i].end());
            adj[i].erase(std::unique(adj[i].begin(),adj[i].end()),adj[i].end());
        }
    }
    return csr(adj);
}
}

NB_MODULE(_regularize_segments,m)
{
    m.def("regularize",&regularize,nb::call_guard<nb::gil_scoped_release>());
    m.def("groups",&get_groups,nb::call_guard<nb::gil_scoped_release>());
    m.def("unique",&get_unique,nb::call_guard<nb::gil_scoped_release>());
    m.def("neighbors",&get_neighbors,nb::call_guard<nb::gil_scoped_release>());
}
