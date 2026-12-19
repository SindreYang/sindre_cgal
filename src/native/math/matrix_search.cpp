// Native CGAL Matrix_search adapters. API indices refer to unpadded input.
#include "compas.h"
#include <CGAL/Dynamic_matrix.h>
#include <CGAL/monotone_matrix_search.h>
#include <CGAL/sorted_matrix_search.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/vector.h>
#include <algorithm>
#include <cmath>
#include <optional>

namespace {
using M = compas::RowMatrixXd;
using I = Eigen::VectorXi;
using Match = std::optional<std::tuple<double,int,int,int>>;

struct Row_scores {
    // Original leftmost index is an intrinsic tie break. In 6.2.1 the
    // custom comparison does not propagate to the recursive call.
    using Value = std::pair<double,int>;
    const M& m;
    bool minimize;
    int number_of_rows() const { return static_cast<int>(m.rows()); }
    int number_of_columns() const { return static_cast<int>(m.cols()); }
    Value operator()(int i,int j) const { return {minimize?-m(i,j):m(i,j),-j}; }
};

I row_extrema(const M& input,bool minimize)
{
    if (input.cols()<1 || input.cols()>100000 || input.rows()>100000 ||
        input.size()>2000000 || !input.allFinite())
        throw std::invalid_argument("Expected a finite matrix with at least one column and at most 2000000 entries");
    const Row_scores m{input,minimize};
    I result(input.rows());
    if (!input.rows()) return result;
    if (input.cols()==1) {
        result.setZero();
        return result;
    }
    if (input.rows()==1) {
        int best=0;
        for (int j=1;j<input.cols();++j) if (m(0,best)<m(0,j)) best=j;
        result(0)=best;
        return result;
    }

    // 等价的全单调性检查：列对中右侧首次严格胜出后不允许再输。
    const auto columns=static_cast<long long>(input.cols());
    if (input.rows()*columns*(columns-1)/2 > 20000000)
        throw std::invalid_argument("Total-monotonicity verification exceeds 20000000 comparisons");
    for (int j=0;j<input.cols();++j) {
        for (int k=j+1;k<input.cols();++k) {
            bool right_wins=false;
            for (int i=0;i<input.rows();++i) {
                const bool improves=minimize?input(i,k)<input(i,j):input(i,j)<input(i,k);
                if (right_wins && !improves)
                    throw std::invalid_argument("Expected a totally monotone matrix in the requested order");
                right_wins=improves;
            }
        }
    }
    CGAL::monotone_matrix_search(CGAL::dynamic_matrix(m),result.data());
    if ((result.array()<0).any() || (result.array()>=input.cols()).any())
        throw std::runtime_error("Invalid index from CGAL monotone matrix search");
    // Native recursion results must still meet the documented leftmost tie.
    for (int i=0;i<input.rows();++i) {
        const auto best=m(i,result(i));
        for (int j=0;j<input.cols();++j)
            if (best<m(i,j))
                throw std::runtime_error("CGAL row extremum does not satisfy the leftmost contract");
    }
    return result;
}

struct Square {
    using Value=double;
    const M* input;
    int id;
    int n;
    int number_of_rows() const { return n; }
    int number_of_columns() const { return n; }
    double operator()(int i,int j) const {
        // Independently pad each real axis, avoiding crossed limits in the
        // upstream Padded_matrix adapter for rectangular shapes.
        return (*input)((std::min)(i,static_cast<int>(input->rows())-1),
                        (std::min)(j,static_cast<int>(input->cols())-1));
    }
};

auto prepare(const std::vector<M>& matrices)
{
    if (matrices.size()>128) throw std::invalid_argument("At most 128 sorted matrices are allowed");
    std::vector<Square> views;
    Eigen::Index count=0;
    int max_side=0;
    for (std::size_t id=0;id<matrices.size();++id) {
        const auto& a=matrices[id];
        if (!a.size()) continue;
        if (a.size()>2000000-count || !a.allFinite())
            throw std::invalid_argument("Expected at most 2000000 finite values across the sorted matrices");
        count+=a.size();
        for (int i=0;i<a.rows();++i) {
            for (int j=0;j<a.cols();++j)
                if ((i && a(i,j)<a(i-1,j)) || (j && a(i,j)<a(i,j-1)))
                    throw std::invalid_argument("Each matrix must be nondecreasing on both axes");
        }
        int side=static_cast<int>((std::max)(a.rows(),a.cols()));
        views.push_back({&a,static_cast<int>(id),side});
        max_side=(std::max)(max_side,side);
    }
    if (max_side*static_cast<long long>(views.size())>2000000)
        throw std::invalid_argument("Virtual padded matrix family exceeds native search budget");
    return views;
}

Match search(const std::vector<Square>& views,double bound)
{
    std::vector<Square> feasible;
    for (const auto& v:views)
        if (v(v.n-1,v.n-1)>=bound) feasible.push_back(v);
    if (feasible.empty()) return std::nullopt;
    const auto compare=[bound](double value) { return value>=bound; };
    const double value=CGAL::sorted_matrix_search(feasible.begin(),feasible.end(),
        CGAL::sorted_matrix_search_traits_adaptor(compare,feasible.front()));
    if (!compare(value)) throw std::runtime_error("CGAL sorted-matrix result misses the threshold");

    // Intentionally recover stable matrix / row / column order, without
    // letting padding add duplicate row IDs. The first row witness is unique
    // by policy, even if the native value is shared by many matrices.
    for (const auto& v:feasible) {
        const auto& a=*v.input;
        for (int i=0;i<a.rows();++i) {
            if (a(i,0)>value) break;
            if (a(i,a.cols()-1)<value) continue;
            const auto* row=a.data()+i*a.cols();
            const auto* hit=std::lower_bound(row,row+a.cols(),value);
            if (hit!=row+a.cols() && *hit==value)
                return std::make_tuple(value,v.id,i,static_cast<int>(hit-row));
        }
    }
    throw std::runtime_error("CGAL sorted-matrix result has no source entry");
}

Match lower_bound(const std::vector<M>& matrices,double bound)
{
    if (!std::isfinite(bound)) throw std::invalid_argument("Expected a finite threshold");
    return search(prepare(matrices),bound);
}

Match find_feasible(const std::vector<M>& matrices,const nb::callable& predicate)
{
    const auto views=prepare(matrices);
    if (views.empty()) return std::nullopt;
    std::vector<double> values;
    for (const auto& v:views)
        values.insert(values.end(),v.input->data(),v.input->data()+v.input->size());
    std::sort(values.begin(),values.end());
    values.erase(std::unique(values.begin(),values.end()),values.end());
    if (values.size()>100000) throw std::invalid_argument("Predicate mode allows at most 100000 distinct values");

    // A non-monotonic predicate would violate CGAL's elimination invariant.
    // Evaluate only captured scalar values with the GIL and freeze the true suffix.
    std::optional<double> threshold;
    for (double value:values) {
        nb::object result=predicate(value);
        if (!PyBool_Check(result.ptr())) throw std::invalid_argument("Feasibility predicate must return a bool");
        if (result.ptr()==Py_True) {
            if (!threshold) threshold=value;
        } else if (threshold) {
            throw std::invalid_argument("Feasibility predicate must be monotonic on the matrix values");
        }
    }
    if (!threshold) return std::nullopt;
    nb::gil_scoped_release release;
    return search(views,*threshold);
}
}

NB_MODULE(_matrix_search,m)
{
    m.def("row_extrema",&row_extrema,"values"_a,"minimize"_a,
          nb::call_guard<nb::gil_scoped_release>());
    m.def("lower_bound",&lower_bound,"matrices"_a,"bound"_a,
          nb::call_guard<nb::gil_scoped_release>());
    m.def("find_feasible",&find_feasible,"matrices"_a,"predicate"_a);
}
