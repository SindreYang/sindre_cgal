// 精确凸包距离及见证点，支持低秩和任意输入维数。
#include "compas.h"
#include "exact_fraction_output.h"
#include <CGAL/Homogeneous_d.h>
#include <CGAL/MP_Float.h>
#include <CGAL/Polytope_distance_d.h>
#include <CGAL/Polytope_distance_d_traits_d.h>
#include <CGAL/Quotient.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/vector.h>
#include <cmath>
#include <iterator>
#include <memory>
#include <mutex>
#include <optional>
#include <limits>

namespace {
namespace X = sindre::exact_output;
using Exact=CGAL::MP_Float;
using K=CGAL::Homogeneous_d<Exact>;
using Solver=CGAL::Polytope_distance_d<CGAL::Polytope_distance_d_traits_d<K>>;
using Matrix=compas::RowMatrixXd;
using Ids=Eigen::VectorXi;

std::vector<K::Point_d> points(const Matrix& m)
{
    std::vector<K::Point_d> out;
    if (!m.rows()) return out;
    const auto dim=static_cast<int>(m.cols());
    std::vector<Exact> v(dim+1,Exact(1));
    out.reserve(m.rows());
    for (Eigen::Index i=0;i<m.rows();++i) {
        for (int j=0;j<dim;++j) v[j]=Exact(m(i,j));
        out.emplace_back(dim,v.begin(),v.end());
    }
    return out;
}

template<class It>
Eigen::VectorXd witness(It first,It end,int dim)
{
    const std::vector<Exact> v(first,end);
    if (v.size()!=static_cast<std::size_t>(dim)+1 || v.back()==0)
        throw std::runtime_error("Invalid homogeneous witness point");
    Eigen::VectorXd p(dim);
    for (int j=0;j<dim;++j) p(j)=CGAL::to_double(CGAL::Quotient<Exact>(v[j],v.back()));
    if (!p.allFinite()) throw std::overflow_error("Witness point exceeds float64 range");
    return p;
}

template<class It>
Ids support(It first,It end,Eigen::Index rows)
{
    Ids ids(std::distance(first,end));
    Eigen::Index i=0;
    for (;first!=end;++first) {
        const auto index=*first;
        if (index<0 || index>=rows) throw std::runtime_error("Invalid support index");
        ids(i++)=static_cast<int>(index);
    }
    return ids;
}

std::tuple<double,Eigen::VectorXd,Eigen::VectorXd,Ids,Ids>
distance(const Matrix& a,const Matrix& b)
{
    const auto limit=(std::numeric_limits<int>::max)();
    if (a.rows()==0 || b.rows()==0 || a.cols()==0 || a.cols()!=b.cols() ||
        a.cols()>(limit-2)/2 || a.rows()>limit-2*a.cols()-b.rows() || !a.allFinite() || !b.allFinite())
        throw std::invalid_argument("Expected nonempty finite point sets of matching positive dimension");
    const auto left=points(a),right=points(b);
    const Solver solver(left.begin(),left.end(),right.begin(),right.end());
    if (!solver.is_finite() || !solver.is_valid()) throw std::runtime_error("CGAL convex distance failed");
    const auto numerator=solver.squared_distance_numerator();
    const auto denominator=solver.squared_distance_denominator();
    const double d=CGAL::to_double(CGAL::Quotient<Exact>(numerator,denominator));
    if (!std::isfinite(d) || d<0 || (d==0 && numerator!=0))
        throw std::overflow_error("Squared distance is outside float64 range");
    const auto dim=static_cast<int>(a.cols());
    auto p=witness(solver.realizing_point_p_coordinates_begin(),solver.realizing_point_p_coordinates_end(),dim);
    auto q=witness(solver.realizing_point_q_coordinates_begin(),solver.realizing_point_q_coordinates_end(),dim);
    if (d>0 && p==q) throw std::overflow_error("Distinct witnesses coincide at float64 precision");
    return {d,std::move(p),std::move(q),
            support(solver.support_points_p_indices_begin(),solver.support_points_p_indices_end(),a.rows()),
            support(solver.support_points_q_indices_begin(),solver.support_points_q_indices_end(),b.rows())};
}

using XResult = std::tuple<X::Fraction,std::vector<X::Fraction>,std::vector<X::Fraction>,
                           std::vector<int>,std::vector<int>>;

template<class It>
std::vector<X::Fraction> exact_witness(It first,It end,int dimension)
{
    if (std::distance(first,end)!=dimension+1 || *(end-1)==0)
        throw std::runtime_error("Invalid homogeneous witness point");
    std::vector<X::Fraction> result;
    for (;first!=end;++first) result.push_back(X::encode(X::to_rational(*first)));
    return result;
}

class State {
    std::unique_ptr<Solver> solver_=std::make_unique<Solver>();
    std::mutex lock_;
    int left_count() const { return solver_->number_of_points_p(); }
    int right_count() const { return solver_->number_of_points_q(); }

    static void validate(const Matrix& m)
    {
        if (m.rows()>10000 || (m.rows() && (m.cols()<1 || m.cols()>64)) || !m.allFinite())
            throw std::invalid_argument("Expected finite points of dimension 1..64");
    }

    void commit(std::unique_ptr<Solver> candidate)
    {
        if (!candidate->is_valid()) throw std::runtime_error("Invalid CGAL convex distance state");
        solver_.swap(candidate);
    }

public:
    void set_points(const Matrix& left,const Matrix& right)
    {
        validate(left);
        validate(right);
        if (left.rows()+right.rows()>10000 ||
            (left.rows() && right.rows() && left.cols()!=right.cols()))
            throw std::invalid_argument("Matching dimensions and at most 10000 points required");
        std::lock_guard guard(lock_);
        const auto a=points(left), b=points(right);
        auto candidate=std::make_unique<Solver>();
        candidate->set(a.begin(),a.end(),b.begin(),b.end());
        commit(std::move(candidate));
    }

    void change_side(const Matrix& values,bool left,bool append)
    {
        validate(values);
        std::lock_guard guard(lock_);
        if (append && !values.rows()) return;
        const int current=left?left_count():right_count();
        const int other=left?right_count():left_count();
        const auto new_count=(append?current:0)+values.rows();
        if (other+new_count>10000 ||
            (values.rows() && (other || (append && current)) &&
             values.cols()!=solver_->ambient_dimension()))
            throw std::invalid_argument("Matching dimensions and at most 10000 points required");
        const auto begin=left?solver_->points_p_begin():solver_->points_q_begin();
        const auto end=left?solver_->points_p_end():solver_->points_q_end();
        std::vector<K::Point_d> changed;
        changed.reserve(new_count);
        if (append) changed.insert(changed.end(),begin,end);
        auto extra=points(values);
        changed.insert(changed.end(),std::make_move_iterator(extra.begin()),
                                      std::make_move_iterator(extra.end()));

        // Native state changes recompute from scratch. Use a freshly seeded
        // one-sided candidate: upstream deletes its previous raw solver before
        // allocating a new one and may keep old coordinates when degenerate.
        // A failed candidate cannot damage the live state.
        auto candidate=std::make_unique<Solver>();
        if (left) {
            candidate->set_q(solver_->points_q_begin(),solver_->points_q_end());
            if (append) candidate->insert_p(changed.begin(),changed.end());
            else candidate->set_p(changed.begin(),changed.end());
        } else {
            candidate->set_p(solver_->points_p_begin(),solver_->points_p_end());
            if (append) candidate->insert_q(changed.begin(),changed.end());
            else candidate->set_q(changed.begin(),changed.end());
        }
        commit(std::move(candidate));
    }

    std::tuple<int,int,int,int,int,bool,bool> diagnostics()
    {
        std::lock_guard guard(lock_);
        return {solver_->ambient_dimension(),left_count(),right_count(),
                solver_->number_of_support_points_p(),solver_->number_of_support_points_q(),
                solver_->is_degenerate(),solver_->is_valid()};
    }

    std::optional<XResult> exact_result()
    {
        std::lock_guard guard(lock_);
        if (solver_->is_degenerate()) return std::nullopt;
        const auto num = X::to_rational(solver_->squared_distance_numerator());
        const auto den = X::to_rational(solver_->squared_distance_denominator());
        if (num<0 || den<=0) throw std::runtime_error("Invalid exact squared distance");
        const int dim = solver_->ambient_dimension();
        return XResult{X::encode_quotient(num,den),
                exact_witness(solver_->realizing_point_p_coordinates_begin(),
                              solver_->realizing_point_p_coordinates_end(),dim),
                exact_witness(solver_->realizing_point_q_coordinates_begin(),
                              solver_->realizing_point_q_coordinates_end(),dim),
                {solver_->support_points_p_indices_begin(),solver_->support_points_p_indices_end()},
                {solver_->support_points_q_indices_begin(),solver_->support_points_q_indices_end()}};
    }
};
}

NB_MODULE(_convex_distance,m)
{
    m.def("distance",&distance,"left"_a,"right"_a,nb::call_guard<nb::gil_scoped_release>());
    nb::class_<State>(m,"State")
        .def(nb::init<>())
        .def("set_points",&State::set_points,"left"_a,"right"_a,nb::call_guard<nb::gil_scoped_release>())
        .def("change_side",&State::change_side,"points"_a,"left"_a,"append"_a,nb::call_guard<nb::gil_scoped_release>())
        .def("diagnostics",&State::diagnostics,nb::call_guard<nb::gil_scoped_release>())
        .def("exact_result",&State::exact_result,nb::call_guard<nb::gil_scoped_release>());
}
