// 使用 CGAL 代数结构和分数 traits 将浮点平面行化为本原整数形式。
#include "compas.h"
#include <CGAL/Algebraic_structure_traits.h>
#include <CGAL/Exact_integer.h>
#include <CGAL/Exact_rational.h>
#include <CGAL/Fraction_traits.h>
#include <array>
#include <sstream>
#include <stdexcept>

namespace {
using Z=CGAL::Exact_integer;
using Q=CGAL::Exact_rational;
using Matrix=compas::RowMatrixXd;
using Rows=Eigen::Ref<const Matrix>;

nb::list normalize(Rows x,bool oriented)
{
    if ((x.cols()!=3 && x.cols()!=4) || !x.allFinite())
        throw std::invalid_argument("Expected finite Nx3 lines or Nx4 planes");
    using AST=CGAL::Algebraic_structure_traits<Z>;
    const typename AST::Gcd gcd;
    const typename AST::Integral_division divide;
    typename CGAL::Fraction_traits<Q>::Decompose exact_fraction;
    nb::list output;
    const auto pyint=nb::module_::import_("builtins").attr("int");
    for (Eigen::Index i=0;i<x.rows();++i) {
        if ((x.row(i).head(x.cols()-1).array()==0.).all())
            throw std::invalid_argument("Hyperplane normal cannot be zero");
        std::array<Z,4> numerator, denominator;
        Z multiple(1);
        for (Eigen::Index j=0;j<x.cols();++j) {
            exact_fraction(Q(x(i,j)),numerator[j],denominator[j]);
            multiple = divide(multiple,gcd(multiple,denominator[j])) * denominator[j];
        }
        Z common(0);
        int first=-1;
        for (Eigen::Index j=0;j<x.cols();++j) {
            numerator[j] *= divide(multiple,denominator[j]);
            Z abs_n=numerator[j]>=Z(0) ? numerator[j] : Z(-numerator[j]);
            common = gcd(common,abs_n);
            if (first<0 && abs_n!=Z(0)) first=static_cast<int>(j);
        }
        if (!oriented && numerator[first]<Z(0)) common = -common;
        nb::list row;
        for (Eigen::Index j=0;j<x.cols();++j) {
            std::ostringstream digits;
            digits << divide(numerator[j],common);
            row.append(pyint(digits.str().c_str()));
        }
        output.append(std::move(row));
    }
    return output;
}
}
NB_MODULE(_canonical_hyperplanes,m) { m.def("normalize",&normalize); }
