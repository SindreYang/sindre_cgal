// CGAL 6.2.1 QP_solver: standalone exact LP and convex QP certificates.
#include "compas.h"
#include "exact_fraction_output.h"
#include <CGAL/BOOST_MP_arithmetic_kernel.h>
#include <CGAL/QP_functions.h>
#include <CGAL/QP_models.h>
#include <CGAL/QP_options.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/vector.h>
#include <cmath>
#include <memory>
#include <mutex>
#include <optional>

namespace {
namespace X = sindre::exact_output;
using Q = X::Rational;
using Matrix = compas::RowMatrixXd;
using V = Eigen::VectorXd;
using I = Eigen::VectorXi;
using Program = CGAL::Quadratic_program<double>;
using Solution = CGAL::Quadratic_program_solution<Q>;
using Rows = std::vector<X::Fraction>;
using Snapshot = std::tuple<int, int, Rows, std::optional<X::Fraction>,
                            std::vector<int>, std::vector<int>, Rows>;

void require_convex(const Matrix& h)
{
    const int n = static_cast<int>(h.rows());
    std::vector<Q> triangular;
    triangular.reserve(n * (n + 1) / 2);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            if (h(i,j) != h(j,i))
                throw std::invalid_argument("The Hessian must be exactly symmetric");
            triangular.emplace_back(h(i,j));
        }
    }

    // 有理 Schur 补：半正定矩阵的零主元所在行列必须为零。
    const auto at = [&](int i,int j) -> Q& { return triangular[i * (i + 1) / 2 + j]; };
    for (int k = 0; k < n; ++k) {
        const Q& pivot = at(k,k);
        if (pivot < 0)
            throw std::invalid_argument("The Hessian must be positive semidefinite");
        if (pivot == 0) {
            for (int i = k + 1; i < n; ++i)
                if (at(i,k) != 0)
                    throw std::invalid_argument("The Hessian must be positive semidefinite");
            continue;
        }
        for (int i = k + 1; i < n; ++i) {
            if (at(i,k) == 0) continue;
            const Q ratio = at(i,k) / pivot;
            for (int j = k + 1; j <= i; ++j)
                at(i,j) -= ratio * at(j,k);
        }
    }
}

struct Model {
    Program program;
    const bool linear;
    const bool nonnegative;
    bool filtered_range = true;

    Model(const V& c,const Matrix& a,const V& b,const I& r,
          const Matrix& h,const V& lower,const V& upper,double c0,bool nn)
        : program(CGAL::SMALLER,false,0.,false,0.), linear(h.rows()==0 && h.cols()==0),
          nonnegative(nn)
    {
        if (c.size() < 1 || c.size() > 128 || a.rows() > 512 || a.cols() != c.size() ||
            b.size() != a.rows() || r.size() != a.rows() || lower.size() != c.size() ||
            upper.size() != c.size() || (!linear && (h.rows()!=c.size() || h.cols()!=c.size())))
            throw std::invalid_argument("Expected 1..128 variables, up to 512 constraints, and matching shapes");
        if (!a.allFinite() || !b.allFinite() || !c.allFinite() || !h.allFinite() || !std::isfinite(c0))
            throw std::invalid_argument("LP/QP coefficients must be finite");
        if (!linear) require_convex(h);

        // 极端缩放的系数可走纯精确选元，不进入 double 过滤。
        const auto track = [&](double value) {
            const double x = std::abs(value);
            if (x != 0. && (x < 0x1p-128 || x > 0x1p128)) filtered_range = false;
        };
        for (int j = 0; j < c.size(); ++j) {
            const bool fl = std::isfinite(lower(j)), fu = std::isfinite(upper(j));
            if ((!fl && !(lower(j)<0.)) || (!fu && !(upper(j)>0.)) || lower(j) > upper(j))
                throw std::invalid_argument("Invalid variable bounds");
            if (nonnegative && (lower(j) != 0. || fu))
                throw std::invalid_argument("The specialized nonnegative solver uses only [0,+inf) bounds");
            program.set_c(j,c(j));
            program.set_l(j,fl,fl?lower(j):0.);
            program.set_u(j,fu,fu?upper(j):0.);
            track(c(j));
            if (fl) track(lower(j));
            if (fu) track(upper(j));
            if (!linear) {
                for (int k = 0; k <= j; ++k) {
                    // CGAL 的 set_d 存 2D；用户 Hessian 对应目标 x'Hx/2。
                    if (h(j,k)!=0.) program.set_d(j,k,h(j,k));
                    track(h(j,k));
                }
            }
        }
        program.set_c0(c0);
        for (int i = 0; i < a.rows(); ++i) {
            CGAL::Comparison_result relation;
            switch (r(i)) {
                case -1: relation = CGAL::SMALLER; break;
                case  0: relation = CGAL::EQUAL; break;
                case  1: relation = CGAL::LARGER; break;
                default: throw std::invalid_argument("Invalid constraint relation");
            }
            program.set_b(i,b(i));
            program.set_r(i,relation);
            track(b(i));
            for (int j = 0; j < a.cols(); ++j) {
                if (a(i,j)!=0.) program.set_a(j,i,a(i,j));
                track(a(i,j));
            }
        }
    }

    bool verifies(Solution& solution) const
    {
        if (nonnegative)
            return linear ? solution.solves_nonnegative_linear_program(program)
                          : solution.solves_nonnegative_quadratic_program(program);
        return linear ? solution.solves_linear_program(program)
                      : solution.solves_quadratic_program(program);
    }
};

template<class It, class Convert>
Rows exact_values(It first,It end,Convert convert)
{
    Rows result;
    for (;first!=end;++first) result.push_back(convert(*first));
    return result;
}

class Outcome {
    // CGAL 求解器保存原模型的迭代器；解先销毁，模型后销毁。
    std::shared_ptr<const Model> source_;
    Solution solution_;
    std::mutex lock_;
public:
    Outcome(std::shared_ptr<const Model> source, Solution solved)
        : source_(std::move(source)), solution_(std::move(solved)) {}

    bool verify(const Model& candidate)
    {
        if (source_->linear != candidate.linear || source_->nonnegative != candidate.nonnegative)
            return false;
        std::lock_guard guard(lock_);
        return candidate.verifies(solution_);
    }

    Snapshot get_snapshot()
    {
        std::lock_guard guard(lock_);
        int status;
        Rows primal, certificate;
        std::optional<X::Fraction> objective;
        std::vector<int> basis_variables,basis_constraints;
        const auto quotient = [](const auto& q) { return X::encode_quotient(q.numerator(),q.denominator()); };
        if (solution_.is_optimal()) {
            status = 0;
            objective = quotient(solution_.objective_value());
            certificate = exact_values(solution_.optimality_certificate_begin(),
                                       solution_.optimality_certificate_end(),quotient);
            basis_variables.assign(solution_.basic_variable_indices_begin(),solution_.basic_variable_indices_end());
            basis_constraints.assign(solution_.basic_constraint_indices_begin(),solution_.basic_constraint_indices_end());
        } else if (solution_.is_infeasible()) {
            status = 1;
            certificate = exact_values(solution_.infeasibility_certificate_begin(),
                                       solution_.infeasibility_certificate_end(),X::encode);
        } else if (solution_.is_unbounded()) {
            status = 2;
            certificate = exact_values(solution_.unboundedness_certificate_begin(),
                                       solution_.unboundedness_certificate_end(),X::encode);
        } else {
            throw std::runtime_error("Unexpected CGAL solver status");
        }
        if (status != 1) {
            primal = exact_values(solution_.variable_values_begin(),solution_.variable_values_end(),quotient);
            if (primal.size() != static_cast<std::size_t>(source_->program.get_n()))
                throw std::runtime_error("Invalid CGAL primal extent");
        }
        const int expected = status == 2 ? source_->program.get_n() : source_->program.get_m();
        if (certificate.size() != static_cast<std::size_t>(expected))
            throw std::runtime_error("Invalid CGAL certificate extent");
        return {status, solution_.number_of_iterations(), std::move(primal), std::move(objective),
                std::move(basis_variables), std::move(basis_constraints), std::move(certificate)};
    }
};

std::shared_ptr<Outcome> solve(const std::shared_ptr<Model>& model,const std::string& pricing)
{
    CGAL::Quadratic_program_pricing_strategy strategy;
    if (pricing == "bland") strategy = CGAL::QP_BLAND;
    else if (pricing == "dantzig") strategy = CGAL::QP_DANTZIG;
    else if (pricing == "partial_dantzig") strategy = CGAL::QP_PARTIAL_DANTZIG;
    else if (pricing == "filtered_dantzig") strategy = CGAL::QP_FILTERED_DANTZIG;
    else if (pricing == "partial_filtered_dantzig") strategy = CGAL::QP_PARTIAL_FILTERED_DANTZIG;
    else if (pricing == "default") strategy = CGAL::QP_CHOOSE_DEFAULT;
    else throw std::invalid_argument("Unknown CGAL pricing strategy");
    if (!model->filtered_range && (strategy == CGAL::QP_FILTERED_DANTZIG ||
        strategy == CGAL::QP_PARTIAL_FILTERED_DANTZIG || strategy == CGAL::QP_CHOOSE_DEFAULT))
        throw std::invalid_argument("Scale coefficients or select a non-filtered pricing strategy");
    CGAL::Quadratic_program_options options;
    options.set_pricing_strategy(strategy);
    const auto& p = model->program;
    Solution solved = model->nonnegative
        ? (model->linear ? CGAL::solve_nonnegative_linear_program(p,Q(),options)
                         : CGAL::solve_nonnegative_quadratic_program(p,Q(),options))
        : (model->linear ? CGAL::solve_linear_program(p,Q(),options)
                         : CGAL::solve_quadratic_program(p,Q(),options));
    if (!model->verifies(solved))
        throw std::runtime_error("CGAL failed exact certificate verification: " + solved.get_error());
    return std::make_shared<Outcome>(model,std::move(solved));
}
}

NB_MODULE(_quadratic_program,m)
{
    nb::class_<Model>(m,"Model");
    nb::class_<Outcome>(m,"Outcome")
        .def("verify",&Outcome::verify,"model"_a,nb::call_guard<nb::gil_scoped_release>())
        .def("get_snapshot",&Outcome::get_snapshot,nb::call_guard<nb::gil_scoped_release>());
    m.def("make_model",[](const V& c,const Matrix& a,const V& b,const I& r,
                          const Matrix& h,const V& lower,const V& upper,double c0,bool nn) {
        return std::make_shared<Model>(c,a,b,r,h,lower,upper,c0,nn);
    },"linear"_a,"matrix"_a,"rhs"_a,"relations"_a,"hessian"_a,"lower"_a,"upper"_a,
    "constant"_a,"nonnegative"_a,nb::call_guard<nb::gil_scoped_release>());
    m.def("solve",&solve,"model"_a,"pricing"_a,nb::call_guard<nb::gil_scoped_release>());
}
