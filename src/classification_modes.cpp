#include "classification_modes_common.h"
#include <CGAL/Classification/Cluster.h>
#include <CGAL/Classification/Feature/Cluster_mean_of_feature.h>
#include <CGAL/Classification/Feature/Cluster_size.h>
#include <CGAL/Classification/Feature/Cluster_variance_of_feature.h>
#include <CGAL/Classification/Feature/Cluster_vertical_extent.h>
#include <CGAL/Classification/Sum_of_weighted_features_classifier.h>
#ifdef CLASSIFICATION_TRAINING_QUICK_ESTIMATION
#error "CGAL 6.2.1 full-sample classifier overlay is required"
#endif
#include <map>

void register_classification_features(nb::module_&);
void register_classification_neighborhood(nb::module_&);

namespace {
using namespace classification_modes;
using Weighted=C::Sum_of_weighted_features_classifier;

std::tuple<Index,Mat,std::vector<std::string>> cluster_features(Rows xyz,IRows membership,Rows point_features)
{
    const auto points=load_points(xyz,1,false);
    if (membership.rows()!=xyz.rows() || membership.cols()!=1
        || point_features.rows()!=xyz.rows() || point_features.cols()>128)
        throw std::invalid_argument("Expected one cluster label and feature row per point");
    using Cluster=C::Cluster<Points,Pmap>;
    using Clusters=std::vector<Cluster>;
    std::map<int,std::vector<std::size_t>> groups;
    for (Eigen::Index i=0;i<membership.rows();++i) {
        const auto label=membership(i,0);
        if (label<-1) throw std::invalid_argument("Cluster labels must be nonnegative or -1");
        if (label>=0) groups[label].push_back(std::size_t(i));
    }
    if (groups.empty()) throw std::invalid_argument("At least one point must belong to a cluster");
    Index labels(groups.size());
    Clusters clusters;
    clusters.reserve(groups.size());
    std::size_t i=0;
    for (const auto& [label,group]:groups) {
        labels(i++)=label;
        clusters.emplace_back(points,Pmap{});
        for (const auto row:group) clusters.back().insert(row);
    }
    C::Feature_set per_point,results;
    if (point_features.cols()) feature_columns(point_features,per_point);
    results.add<C::Feature::Cluster_size>(clusters);
    results.add<C::Feature::Cluster_vertical_extent>(clusters);
    for (std::size_t j=0;j<per_point.size();++j) {
        const auto mean=results.add<C::Feature::Cluster_mean_of_feature>(clusters,per_point[j]);
        results.add<C::Feature::Cluster_variance_of_feature>(clusters,per_point[j],mean);
    }
    auto [matrix,names]=read_features(results,clusters.size());
    return {std::move(labels),std::move(matrix),std::move(names)};
}

std::tuple<Index,Mat> weighted_classify(Rows x,Rows weights,IRows effects)
{
    if (weights.rows()!=1 || weights.cols()!=x.cols() || x.cols()>64
        || effects.cols()!=x.cols() || effects.rows()<2 || effects.rows()>64
        || !weights.allFinite() || (weights.array()<0.).any() || (weights.array()>1e15).any()
        || ((weights.array()>0.) && (weights.array()<1e-20)).any()
        || (effects.array()<0).any() || (effects.array()>2).any()
        || x.rows()*double(effects.rows())>10000000.)
        throw std::invalid_argument("Invalid classifier weights or effect table");
    C::Label_set labels;
    C::Feature_set features;
    feature_columns(x,features);
    add_labels(labels,effects.rows());
    Weighted model(labels,features);
    for (Eigen::Index j=0;j<x.cols();++j) {
        model.set_weight(std::size_t(j),float(weights(0,j)));
        for (Eigen::Index l=0;l<effects.rows();++l)
            model.set_effect(std::size_t(l),std::size_t(j),static_cast<Weighted::Effect>(effects(l,j)));
    }
    Index index(x.rows());
    Mat scores(x.rows(),effects.rows());
    std::vector<float> raw;
    for (Eigen::Index i=0;i<x.rows();++i) {
        model(std::size_t(i),raw);
        const auto best=std::max_element(raw.begin(),raw.end());
        if (best==raw.end() || !(*best>0.f))
            throw std::runtime_error("No usable classification score");
        index(i)=static_cast<int>(std::distance(raw.begin(),best));
        for (std::size_t j=0;j<raw.size();++j) scores(i,j)=raw[j];
    }
    if (!scores.allFinite()) throw std::runtime_error("Non-finite weighted model score");
    return {std::move(index),std::move(scores)};
}

// Full-sample effect preflight mirrors 6.2.1 thresholds. With no useful column
// the upstream train() casts trials / 0 to size_t. Reject before entry.
bool distinct_signal(Rows x,const std::vector<std::vector<std::size_t>>& groups)
{
    const float factor=std::pow(1e5f/1e-5f,1.f/100.f);
    for (Eigen::Index j=0;j<x.cols();++j) {
        int useful=0;
        float weight=1e-5f;
        for (int trial=0;trial<100;++trial,weight*=factor) {
            const auto norm=[&](std::size_t i){return (std::max)(0.f,(std::min)(1.f,float(x(i,j))/weight));};
            int first=-1;
            bool separates=false;
            for (const auto& group:groups) {
                float mean=0.f,sd=0.f;
                for (auto row:group) mean+=norm(row);
                mean/=group.size();
                for (auto row:group) {
                    const float d=norm(row)-mean;
                    sd+=d*d;
                }
                sd=std::sqrt(sd/group.size());
                const int effect=mean-sd>2./3.?0:mean+sd<1./3.?2:1;
                if (first<0) first=effect;
                else if (effect!=first) {separates=true;break;}
            }
            if (separates && ++useful>=2) return true;
        }
    }
    return false;
}

std::tuple<Index,Mat,Int,double> weighted_train(Rows x,IRows labels_in,int trials)
{
    if (labels_in.rows()!=x.rows() || labels_in.cols()!=1 || x.cols()>64 || trials<1 || trials>2048)
        throw std::invalid_argument("Invalid weighted classifier training settings");
    C::Feature_set features;
    feature_columns(x,features);
    std::map<int,std::vector<std::size_t>> labeled;
    for (Eigen::Index i=0;i<labels_in.rows();++i) {
        if (labels_in(i,0)<-1) throw std::invalid_argument("Labels must be nonnegative or -1");
        if (labels_in(i,0)>=0) labeled[labels_in(i,0)].push_back(std::size_t(i));
    }
    if (x.rows()*double(x.cols())*labeled.size()*(trials+100.)>1e8)
        throw std::overflow_error("Weighted training exceeds the resource budget");
    C::Label_set labels;
    add_labels(labels,labeled.size());
    std::vector<int> targets(x.rows(),-1);
    std::vector<std::vector<std::size_t>> groups;
    groups.reserve(labeled.size());
    Index classes(labeled.size());
    for (const auto& [label,group]:labeled) {
        const int i=int(groups.size());
        classes(i)=label;
        for (auto row:group) targets[row]=i;
        groups.push_back(group);
    }
    if (!distinct_signal(x,groups))
        throw std::invalid_argument("No feature distinguishes the labeled samples at native weight search scales");
    Weighted model(labels,features);
    const double iou=model.train<CGAL::Sequential_tag>(targets,static_cast<unsigned>(trials));
    Mat weights(1,x.cols());
    Int effects(labels.size(),x.cols());
    for (Eigen::Index f=0;f<x.cols();++f) {
        weights(0,f)=model.weight(std::size_t(f));
        for (std::size_t l=0;l<labels.size();++l) effects(l,f)=int(model.effect(l,std::size_t(f)));
    }
    if (!std::isfinite(iou) || !weights.allFinite()) throw std::runtime_error("CGAL weighted training failed");
    return {std::move(classes),std::move(weights),std::move(effects),iou};
}
}

NB_MODULE(_geometry_classification_modes,m)
{
    register_classification_features(m);
    register_classification_neighborhood(m);
    m.def("cluster_features",&cluster_features,nb::call_guard<nb::gil_scoped_release>());
    m.def("weighted_predict",&weighted_classify,nb::call_guard<nb::gil_scoped_release>());
    m.def("weighted_train",&weighted_train,nb::call_guard<nb::gil_scoped_release>());
}
