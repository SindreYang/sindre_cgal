// CGAL ETHZ 随机森林训练与查询，使用 NumPy 数组提供几何特征。
#include "compas.h"
#include <CGAL/Classification/ETHZ/Random_forest_classifier.h>
#include <CGAL/IO/Color.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <mutex>
#include <set>
#include <string>

namespace classification_bridge {
using Matrix=compas::RowMatrixXd;
using Rows=Eigen::Ref<const Matrix>;
using Labels=Eigen::Ref<const Eigen::VectorXi>;
Matrix eigenfeatures(Rows points,int neighbors);

namespace {
namespace C=CGAL::Classification;
using FloatMatrix=Eigen::Matrix<float,Eigen::Dynamic,Eigen::Dynamic,Eigen::RowMajor>;
using Index=Eigen::Index;

FloatMatrix checked_features(Rows features)
{
    if (features.cols()<1 || features.cols()>(std::numeric_limits<int>::max)()
        || features.rows()>(std::numeric_limits<int>::max)() || !features.allFinite()
        || (features.size()>0 && features.cwiseAbs().maxCoeff()>(std::numeric_limits<float>::max)()))
        throw std::invalid_argument("Expected a finite (N,F) feature array in float32 range with F>=1");
    return features.cast<float>();
}

struct ActiveData {
    const FloatMatrix* matrix=nullptr;
};

class Column final : public C::Feature_base {
    const ActiveData& data_;
    Index column_;
public:
    Column(const ActiveData& data,Index column) : data_(data), column_(column) {
        set_name("column_"+std::to_string(column));
    }

    float value(std::size_t row) override {
        if (!data_.matrix || row>=static_cast<std::size_t>(data_.matrix->rows()))
            throw std::runtime_error("CGAL accessed features beyond the active data batch");
        return (*data_.matrix)(row,column_);
    }
};

class BindFeatures {
    ActiveData& slot_;
public:
    BindFeatures(ActiveData& slot,const FloatMatrix& data) : slot_(slot) {slot_.matrix=&data;}
    ~BindFeatures() {slot_.matrix=nullptr;}
};

class Forest {
    Index width_;
    ActiveData active_;
    C::Label_set labels_;
    C::Feature_set features_;
    C::ETHZ::Random_forest_classifier model_;
    Eigen::VectorXi classes_;
    std::mutex mutex_;

    std::pair<Eigen::VectorXi,Matrix> evaluate(Rows queries,bool probabilities) {
        if (queries.cols()!=width_)
            throw std::invalid_argument("Query feature width must equal training feature width");
        const auto converted=checked_features(queries);
        std::scoped_lock lock(mutex_);
        BindFeatures context(active_,converted);
        Eigen::VectorXi result(queries.rows());
        Matrix scores(queries.rows(),probabilities ? classes_.size() : 0);
        std::vector<float> native;
        for (Index i=0;i<queries.rows();++i) {
            model_(i,native);
            if (native.size()!=static_cast<std::size_t>(classes_.size()))
                throw std::runtime_error("CGAL classifier returned a wrong number of scores");
            double sum=0;
            for (Index j=0;j<classes_.size();++j) {
                if (!std::isfinite(native[j]) || native[j]<0.f || native[j]>1.f)
                    throw std::runtime_error("CGAL classifier returned an invalid class score");
                sum+=native[j];
                if (probabilities) scores(i,j)=native[j];
            }
            if (std::abs(sum-1.)>1e-4)
                throw std::runtime_error("CGAL classifier scores do not sum to one");
            result(i)=classes_(std::distance(native.begin(),std::max_element(native.begin(),native.end())));
        }
        return {std::move(result),std::move(scores)};
    }

public:
    Forest(Rows training,Labels targets,int trees,int depth)
        : width_(training.cols()),model_(labels_,features_) {
        if (training.rows()!=targets.rows() || trees<1 || trees>2048 || depth<1 || depth>64)
            throw std::invalid_argument("Invalid label row count, number of trees or depth");
        const auto converted=checked_features(training);
        std::set<int> classes;
        for (Index i=0;i<targets.rows();++i) {
            if (targets(i)<-1)
                throw std::invalid_argument("Labels must be nonnegative or -1 (ignored)");
            if (targets(i)>=0) classes.insert(targets(i));
        }
        if (classes.size()<2)
            throw std::invalid_argument("Training requires two or more labeled classes");
        classes_.resize(classes.size());
        Index i=0;
        for (const auto label : classes) {
            classes_(i++)=label;
            const auto name=std::to_string(label);
            labels_.add(name.c_str(),CGAL::IO::Color(0,0,0));
        }
        std::vector<int> ground_truth(targets.rows(),-1);
        for (Index j=0;j<targets.rows();++j)
            if (targets(j)>=0)
                ground_truth[j]=static_cast<int>(std::lower_bound(classes_.data(),classes_.data()+classes_.size(),
                                                                 targets(j))-classes_.data());
        for (Index j=0;j<width_;++j) features_.add<Column>(active_,j);
        BindFeatures context(active_,converted);
        model_.train<CGAL::Sequential_tag>(ground_truth,true,trees,depth);
    }

    Eigen::VectorXi classes() const {return classes_;}
    Eigen::VectorXi predict(Rows queries) {return evaluate(queries,false).first;}
    Matrix predict_proba(Rows queries) {return evaluate(queries,true).second;}
};
}
}

NB_MODULE(_geometry_classification,m)
{
    using namespace classification_bridge;
    nb::class_<Forest>(m,"Forest")
        .def(nb::init<Rows,Labels,int,int>(),"features"_a,"labels"_a,"trees"_a,"depth"_a,
             nb::call_guard<nb::gil_scoped_release>())
        .def("classes",&Forest::classes)
        .def("predict",&Forest::predict,nb::call_guard<nb::gil_scoped_release>())
        .def("predict_proba",&Forest::predict_proba,nb::call_guard<nb::gil_scoped_release>());
    m.def("eigenfeatures",&eigenfeatures,nb::call_guard<nb::gil_scoped_release>());
}
