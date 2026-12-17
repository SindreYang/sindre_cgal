// CGAL ETHZ 随机森林训练与查询，使用 NumPy 数组提供几何特征。
#include "compas.h"
#include <CGAL/Classification/ETHZ/Random_forest_classifier.h>
#include <CGAL/IO/Color.h>
#include <CGAL/version.h>
#include <algorithm>
#include <bit>
#include <climits>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <limits>
#include <mutex>
#include <set>
#include <sstream>
#include <streambuf>
#include <string>
#include <string_view>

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

// This is the CGAL 6.2.1 ETHZ native layout, not a generic deserializer.
// ForestParams, forest/tree/node writers and AxisAlignedSplitter are the
// layout authorities. Refuse another CGAL version/ABI rather than guess.
constexpr std::size_t max_archive_bytes=8u*1024u*1024u;
constexpr std::uint32_t max_nodes=120000, max_labels=128, max_features=4096;
constexpr std::uint32_t max_trees=2048, max_depth=64, max_training_samples=2'000'000;

void require_forest_abi()
{
    if (CGAL_VERSION_NR!=1060211000 || std::endian::native!=std::endian::little ||
        CHAR_BIT!=8 || sizeof(int)!=4 || sizeof(float)!=4 || !std::numeric_limits<float>::is_iec559)
        throw std::runtime_error("Saved forests require CGAL 6.2.1 and a little-endian int32/IEEE-float32 ABI");
}

struct Model_layout {
    std::uint32_t labels,features,training_samples,in_bag,depth,trees,min_per_node;
};

class Model_cursor {
    std::string_view rest_;
public:
    explicit Model_cursor(std::string_view data):rest_(data) {}
    template<class T>
    T get() {
        if (rest_.size()<sizeof(T))
            throw std::invalid_argument("Truncated ETHZ forest configuration");
        T value;
        std::memcpy(&value,rest_.data(),sizeof(T));
        rest_.remove_prefix(sizeof(T));
        return value;
    }
    bool empty() const noexcept {return rest_.empty();}
};

std::uint32_t read_tree(Model_cursor& c,const Model_layout& model,std::uint32_t expected_depth,
                        std::uint32_t parent_samples,std::uint32_t& nodes)
{
    if (++nodes>max_nodes || expected_depth>model.depth)
        throw std::invalid_argument("ETHZ forest exceeds the bounded node or depth budget");
    const auto leaf=c.get<std::uint8_t>();
    const auto samples=c.get<std::uint32_t>();
    const auto depth=c.get<std::uint32_t>();
    const auto feature=c.get<std::int32_t>();
    const auto threshold=c.get<float>();
    if (leaf>1 || !samples || samples>parent_samples || depth!=expected_depth || !std::isfinite(threshold))
        throw std::invalid_argument("Invalid ETHZ forest node metadata");
    if (leaf) {
        if (feature!=-1 || threshold!=0.f)
            throw std::invalid_argument("Invalid ETHZ forest leaf metadata");
    } else if (depth>=model.depth || samples<model.min_per_node ||
               feature<0 || static_cast<std::uint32_t>(feature)>=model.features) {
        throw std::invalid_argument("Invalid ETHZ forest split metadata");
    }
    double sum=0.;
    for (std::uint32_t j=0;j<model.labels;++j) {
        const float vote=c.get<float>();
        if (!std::isfinite(vote) || vote<0.f || vote>1.f)
            throw std::invalid_argument("Invalid ETHZ forest label votes");
        sum+=vote;
    }
    if (std::abs(sum-1.)>1e-4)
        throw std::invalid_argument("ETHZ forest label votes do not sum to one");
    if (!leaf) {
        const auto left=read_tree(c,model,expected_depth+1,samples,nodes);
        const auto right=read_tree(c,model,expected_depth+1,samples,nodes);
        if (left+right!=samples)
            throw std::invalid_argument("ETHZ forest child sample counts are inconsistent");
    }
    return samples;
}

Model_layout validate_configuration(std::string_view bytes,std::size_t class_count)
{
    require_forest_abi();
    if (bytes.size()>max_archive_bytes || bytes.size()<36 || class_count<2 || class_count>max_labels)
        throw std::invalid_argument("ETHZ forest configuration exceeds its size or class budget");
    Model_cursor c(bytes);
    const Model_layout model{c.get<std::uint32_t>(),c.get<std::uint32_t>(),c.get<std::uint32_t>(),
                            c.get<std::uint32_t>(),c.get<std::uint32_t>(),c.get<std::uint32_t>(),
                            c.get<std::uint32_t>()};
    const auto reduction=c.get<float>();
    const auto trees=c.get<std::uint32_t>();
    if (model.labels!=class_count || !model.features || model.features>max_features ||
        model.training_samples<2 || model.training_samples>max_training_samples ||
        !model.in_bag || model.in_bag>model.training_samples || !model.depth || model.depth>max_depth ||
        !trees || trees!=model.trees || trees>max_trees || model.min_per_node!=5 || reduction!=0.368f)
        throw std::invalid_argument("Invalid ETHZ forest layout or model budget");
    std::uint32_t nodes=0;
    for (std::uint32_t t=0;t<trees;++t)
        if (read_tree(c,model,0,model.in_bag,nodes)!=model.in_bag)
            throw std::invalid_argument("ETHZ forest root sample count disagrees with its parameters");
    if (!c.empty())
        throw std::invalid_argument("Trailing bytes in ETHZ forest configuration");
    return model;
}

class Model_output final : public std::streambuf {
    std::string data_;
    std::streamsize xsputn(const char* block,std::streamsize count) override {
        if (count<0 || static_cast<std::size_t>(count)>max_archive_bytes-data_.size()) return 0;
        data_.append(block,static_cast<std::size_t>(count));
        return count;
    }
    int_type overflow(int_type ch) override {
        if (traits_type::eq_int_type(ch,traits_type::eof())) return traits_type::not_eof(ch);
        const char value=traits_type::to_char_type(ch);
        return xsputn(&value,1)==1?ch:traits_type::eof();
    }
public:
    const std::string& data() const noexcept {return data_;}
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

    void add_schema() {
        for (Index i=0;i<classes_.size();++i) {
            const auto name=std::to_string(classes_(i));
            labels_.add(name.c_str(),CGAL::IO::Color(0,0,0));
        }
        for (Index j=0;j<width_;++j) features_.add<Column>(active_,j);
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
        for (const auto label : classes) classes_(i++)=label;
        add_schema();
        std::vector<int> ground_truth(targets.rows(),-1);
        for (Index j=0;j<targets.rows();++j)
            if (targets(j)>=0)
                ground_truth[j]=static_cast<int>(std::lower_bound(classes_.data(),classes_.data()+classes_.size(),
                                                                 targets(j))-classes_.data());
        BindFeatures context(active_,converted);
        model_.train<CGAL::Sequential_tag>(ground_truth,true,trees,depth);
    }

    Forest(std::string_view raw,const Model_layout& layout,Labels class_ids)
        : width_(layout.features),model_(labels_,features_),classes_(class_ids) {
        for (Index i=0;i<classes_.size();++i)
            if (classes_(i)<0 || (i && classes_(i-1)>=classes_(i)))
                throw std::invalid_argument("Invalid sorted class IDs for ETHZ forest");
        add_schema();
        std::istringstream stream(std::string(raw),std::ios::in|std::ios::binary);
        stream.exceptions(std::ios::badbit|std::ios::failbit);
        model_.load_configuration(stream);
    }

    nb::bytes save_configuration() {
        require_forest_abi();
        if (width_>max_features || static_cast<std::size_t>(classes_.size())>max_labels)
            throw std::invalid_argument("Forest feature or class budget is too large for persistence");
        Model_output buffer;
        {
            std::scoped_lock lock(mutex_);
            std::ostream stream(&buffer);
            stream.exceptions(std::ios::badbit|std::ios::failbit);
            model_.save_configuration(stream);
        }
        const auto& bytes=buffer.data();
        validate_configuration(bytes,static_cast<std::size_t>(classes_.size()));
        return nb::bytes(bytes.data(),bytes.size());
    }

    Eigen::VectorXi classes() const {return classes_;}
    Eigen::VectorXi predict(Rows queries) {return evaluate(queries,false).first;}
    Matrix predict_proba(Rows queries) {return evaluate(queries,true).second;}
};

std::string_view bytes_view(const nb::bytes& data)
{
    return {data.c_str(),data.size()};
}

std::tuple<std::uint32_t,std::uint32_t,std::uint32_t> saved_configuration_info(const nb::bytes& data,std::size_t n_classes)
{
    const auto raw=bytes_view(data);
    nb::gil_scoped_release release;
    const auto layout=validate_configuration(raw,n_classes);
    return {layout.features,layout.trees,layout.depth};
}

std::pair<Eigen::VectorXi,Matrix> predict_saved_configuration_worker(
    const nb::bytes& data,Labels class_ids,Rows queries,bool probabilities)
{
    const auto check=nb::module_::import_("sindre_cgal.isolation").attr("_is_single_task_worker");
    if (!nb::cast<bool>(check()))
        throw std::runtime_error("ETHZ configurations may only be deserialized in a single-task worker");
    const auto raw=bytes_view(data);
    nb::gil_scoped_release release;
    const auto layout=validate_configuration(raw,static_cast<std::size_t>(class_ids.size()));
    if (queries.cols()!=layout.features || queries.rows()>100000 || queries.size()>2000000 ||
        queries.rows()*layout.labels>2000000 ||
        queries.rows()*layout.trees*(layout.depth+1)>32000000)
        throw std::invalid_argument("Saved ETHZ forest prediction exceeds its shape or work budget");
    Forest model(raw,layout,class_ids);
    return probabilities?std::make_pair(Eigen::VectorXi(0),model.predict_proba(queries))
                        :std::make_pair(model.predict(queries),Matrix(0,0));
}
}
}

NB_MODULE(_geometry_classification,m)
{
    using namespace classification_bridge;
    nb::class_<Forest>(m,"Forest")
        .def(nb::init<Rows,Labels,int,int>(),"features"_a,"labels"_a,"trees"_a,"depth"_a,
             nb::call_guard<nb::gil_scoped_release>())
        .def("classes",&Forest::classes)
        .def("save_configuration",&Forest::save_configuration)
        .def("predict",&Forest::predict,nb::call_guard<nb::gil_scoped_release>())
        .def("predict_proba",&Forest::predict_proba,nb::call_guard<nb::gil_scoped_release>());
    m.def("_saved_configuration_info",&saved_configuration_info,"data"_a,"n_classes"_a);
    m.def("_predict_saved_configuration_worker",&predict_saved_configuration_worker,
          "data"_a,"class_ids"_a,"queries"_a,"probabilities"_a);
    m.def("eigenfeatures",&eigenfeatures,nb::call_guard<nb::gil_scoped_release>());
}
