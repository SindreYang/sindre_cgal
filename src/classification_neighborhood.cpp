#include "classification_modes_common.h"
#include <CGAL/Classification/Evaluation.h>
#include <CGAL/Classification/Point_set_neighborhood.h>
#include <CGAL/Classification/classify.h>
#include <CGAL/property_map.h>

namespace {
using namespace classification_modes;
using Float_rows=Eigen::Matrix<float,Eigen::Dynamic,Eigen::Dynamic,Eigen::RowMajor>;

struct Scores {
    const Float_rows& normalized;

    void operator()(std::size_t row,std::vector<float>& out) const
    {
        if (row>=std::size_t(normalized.rows()))
            throw std::runtime_error("Classification requested an invalid score row");
        const float* p=normalized.data()+row*normalized.cols();
        out.assign(p,p+normalized.cols());
    }
};

Index refine_labels(Rows xyz,Rows scores,int k,bool graph_cut,double strength,int subdivisions)
{
    const auto points=load_points(xyz,2);
    if (scores.rows()!=xyz.rows() || scores.cols()<2 || scores.cols()>64 || !scores.allFinite()
        || (scores.array()<0.).any() || xyz.rows()*double(scores.cols())>10000000.
        || k<2 || k>xyz.rows() || !std::isfinite(strength) || strength<0. || strength>1e6
        || subdivisions<1 || subdivisions>128)
        throw std::invalid_argument("Invalid score matrix or classification neighborhood setting");
    if (graph_cut) {
        const double dx=xyz.col(0).maxCoeff()-xyz.col(0).minCoeff();
        const double dy=xyz.col(1).maxCoeff()-xyz.col(1).minCoeff();
        const double area=dx*dy,cell_area=area/subdivisions;
        if (!(cell_area>0.) || !std::isfinite(area))
            throw std::invalid_argument("Native graph cut requires positive finite XY extent");
        const double nx=std::floor(dx/std::sqrt(cell_area))+1.;
        const double ny=std::floor((area/nx)/cell_area)+1.;
        if (!std::isfinite(nx*ny) || nx*ny>4096.)
            throw std::overflow_error("Native classification graph cut subdivision budget exceeded");
    }

    Float_rows normalized(scores.rows(),scores.cols());
    for (Eigen::Index i=0;i<scores.rows();++i) {
        const double scale=scores.row(i).maxCoeff();
        if (!(scale>0.)) throw std::invalid_argument("Each score row needs positive mass");
        const auto vals=(scores.row(i)/scale).eval();
        normalized.row(i)=(vals/vals.sum()).cast<float>();
        if (graph_cut && (normalized.row(i).array()<1e-30f).any())
            throw std::invalid_argument("Graph cut requires strictly positive normalized scores >= 1e-30");
    }

    C::Label_set labels;
    add_labels(labels,scores.cols());
    const C::Point_set_neighborhood<K,Points,Pmap> neighbors(points,Pmap{},CGAL::Sequential_tag());
    const auto query=neighbors.k_neighbor_query(k);
    std::vector<int> result(points.size(),-1);
    if (graph_cut)
        C::classify_with_graphcut<CGAL::Sequential_tag>(
            points,Pmap{},labels,Scores{normalized},query,float(strength),subdivisions,result);
    else
        C::classify_with_local_smoothing<CGAL::Sequential_tag>(
            points,Pmap{},labels,Scores{normalized},query,result);

    Index out(result.size());
    for (std::size_t i=0;i<result.size();++i) {
        if (result[i]<0 || result[i]>=scores.cols())
            throw std::runtime_error("Native classification returned an invalid label");
        out(i)=result[i];
    }
    return out;
}

std::tuple<Int,Mat,Mat> assess(IRows truth,IRows predicted,int count)
{
    if (truth.cols()!=1 || predicted.cols()!=1 || truth.rows()!=predicted.rows()
        || truth.rows()<1 || truth.rows()>max_index)
        throw std::invalid_argument("Expected matching ground truth and predicted label rows");
    C::Label_set labels;
    add_labels(labels,count);
    std::vector<int> a,b;
    a.reserve(truth.rows());
    b.reserve(predicted.rows());
    bool valid=false;
    for (Eigen::Index i=0;i<truth.rows();++i) {
        const int gt=truth(i,0),pr=predicted(i,0);
        if (gt<-1 || pr<-1 || gt>=count || pr>=count)
            throw std::invalid_argument("Labels must be -1 or an existing class column");
        valid=valid || (gt>=0 && pr>=0);
        a.push_back(gt);
        b.push_back(pr);
    }
    if (!valid) throw std::invalid_argument("No comparable labeled samples found");
    C::Evaluation e(labels,a,b);
    Int confusion(count,count);
    Mat per_class(count,4),summary(1,3);
    for (int i=0;i<count;++i) {
        const auto l=labels[i];
        per_class.row(i)<<e.precision(l),e.recall(l),e.f1_score(l),e.intersection_over_union(l);
        // CGAL 6.2.1 Evaluation stores [prediction][ground truth];
        // its confusion accessor exposes that storage order despite the parameter names.
        for (int j=0;j<count;++j) confusion(i,j)=static_cast<int>(e.confusion(labels[j],l));
    }
    summary.row(0)<<e.accuracy(),e.mean_f1_score(),e.mean_intersection_over_union();
    return {std::move(confusion),std::move(per_class),std::move(summary)};
}
}

void register_classification_neighborhood(nb::module_& m)
{
    m.def("neighborhood_classify",&refine_labels,nb::call_guard<nb::gil_scoped_release>());
    m.def("evaluate",&assess,nb::call_guard<nb::gil_scoped_release>());
}
