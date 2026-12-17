#pragma once
#include "compas.h"
#include <CGAL/Classification/Feature_base.h>
#include <CGAL/Classification/Feature_set.h>
#include <CGAL/Classification/Label_set.h>
#include <nanobind/stl/vector.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace classification_modes {
namespace C=CGAL::Classification;
using Mat=compas::RowMatrixXd;
using Int=compas::RowMatrixXi;
using Rows=Eigen::Ref<const Mat>;
using IRows=Eigen::Ref<const Int>;
using K=compas::Kernel;
using Point=compas::Point;
using Points=std::vector<Point>;
using Pmap=CGAL::Identity_property_map<Point>;
using Index=Eigen::VectorXi;
using Named_features=std::tuple<Mat,std::vector<std::string>>;
constexpr auto max_index=(std::numeric_limits<int>::max)();

inline Points load_points(Rows points,int minimum,bool distinct=true)
{
    if (points.cols()!=3 || points.rows()<minimum || points.rows()>max_index
        || !points.allFinite() || points.cwiseAbs().maxCoeff()>1e15)
        throw std::invalid_argument("Expected finite Nx3 points at a usable feature scale");
    Points output;
    std::set<Point> unique;
    output.reserve(points.rows());
    for (Eigen::Index i=0;i<points.rows();++i) {
        output.emplace_back(points(i,0),points(i,1),points(i,2));
        if (distinct && !unique.insert(output.back()).second)
            throw std::invalid_argument("Classification geometry requires distinct points");
    }
    return output;
}

inline void add_labels(C::Label_set& labels,std::size_t count)
{
    if (count<2 || count>64) throw std::invalid_argument("Expected between 2 and 64 classes");
    for (std::size_t i=0;i<count;++i)
        labels.add(std::to_string(i).c_str(),CGAL::IO::Color(0,0,0));
}

inline Named_features read_features(C::Feature_set& features,std::size_t count)
{
    if (features.size()*static_cast<double>(count)>10000000.)
        throw std::overflow_error("Generated feature matrix exceeds its size budget");
    Mat output(count,features.size());
    std::vector<std::string> names;
    names.reserve(features.size());
    for (std::size_t j=0;j<features.size();++j) {
        // CGAL 的原生特征可能延迟计算，value() 需要可变句柄。
        C::Feature_handle f=features[j];
        names.push_back(f->name());
        for (std::size_t i=0;i<count;++i) output(i,j)=f->value(i);
    }
    if (!output.allFinite()) throw std::runtime_error("CGAL returned a non-finite geometric feature");
    return {std::move(output),std::move(names)};
}

class Column : public C::Feature_base {
    const Rows values_;
    Eigen::Index column_;
public:
    Column(Rows values,Eigen::Index column):values_(values),column_(column)
    {set_name("column_"+std::to_string(column));}

    float value(std::size_t row) override
    {
        if (row>=static_cast<std::size_t>(values_.rows()))
            throw std::runtime_error("Classification feature index out of range");
        return float(values_(row,column_));
    }
};

inline void feature_columns(Rows x,C::Feature_set& features)
{
    if (x.cols()<1 || x.cols()>128 || x.rows()<1 || x.rows()>max_index
        || !x.allFinite() || x.cwiseAbs().maxCoeff()>1e18)
        throw std::invalid_argument("Expected bounded finite float32 classifier features");
    for (Eigen::Index j=0;j<x.cols();++j) features.add<Column>(x,j);
}
}
