// CGAL Point_set_2：动态二维点集的闭三角形/矩形查找。
#include "compas.h"
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Point_set_2.h>
#include <algorithm>
#include <iterator>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <vector>

namespace {
using K = CGAL::Exact_predicates_exact_constructions_kernel;
using Point = K::Point_2;
using Tree = CGAL::Point_set_2<K>;
using Handle = Tree::Vertex_handle;
using Rows = Eigen::Ref<const compas::RowMatrixXd>;
using Ids = Eigen::VectorXi;
constexpr int max_int=(std::numeric_limits<int>::max)();

class PlanarPointSet {
    Tree tree_;
    // 重合点只占一个几何顶点，分别记录各自有效的原始行号。
    std::map<Handle,std::set<int>> buckets_;
    std::vector<std::optional<Handle>> handles_;
    bool valid_=true;

    static void check(Rows points)
    {
        if (points.cols()!=2 || points.rows()>max_int || !points.allFinite())
            throw std::invalid_argument("Expected finite (N,2) points");
    }
    void require_valid() const
    {
        if (!valid_) throw std::runtime_error("Point set must be rebuilt after a failed native operation");
    }
    Ids collect(const std::vector<Handle>& found) const
    {
        std::vector<int> ids;
        for (Handle vertex:found) {
            auto which=buckets_.find(vertex);
            if (which==buckets_.end())
                throw std::runtime_error("CGAL returned an unknown or temporary vertex");
            ids.insert(ids.end(),which->second.begin(),which->second.end());
        }
        std::sort(ids.begin(),ids.end());
        ids.erase(std::unique(ids.begin(),ids.end()),ids.end());
        Ids result(ids.size());
        if (!ids.empty()) std::copy(ids.begin(),ids.end(),result.data());
        return result;
    }

public:
    explicit PlanarPointSet(Rows points) { insert(points); }
    PlanarPointSet(const PlanarPointSet&)=delete;
    PlanarPointSet& operator=(const PlanarPointSet&)=delete;

    Ids insert(Rows points)
    {
        require_valid();
        check(points);
        if (static_cast<std::size_t>(points.rows())>max_int-handles_.size())
            throw std::overflow_error("Too many planar point IDs");
        Ids ids(points.rows());
        try {
            Tree::Face_handle hint;
            for (Eigen::Index i=0;i<points.rows();++i) {
                const Point p(points(i,0),points(i,1));
                const auto h=tree_.insert(p,hint);
                hint=h->face();
                const int id=static_cast<int>(handles_.size());
                buckets_[h].insert(id);
                handles_.emplace_back(h);
                ids(i)=id;
            }
        } catch (...) {
            valid_=false;
            throw;
        }
        return ids;
    }

    void remove(const Ids& ids)
    {
        require_valid();
        if (!ids.size()) return;
        std::vector<int> remove_ids(ids.data(),ids.data()+ids.size());
        std::sort(remove_ids.begin(),remove_ids.end());
        if (std::adjacent_find(remove_ids.begin(),remove_ids.end())!=remove_ids.end())
            throw std::invalid_argument("Duplicate point ID in remove batch");
        for (int id:remove_ids)
            if (id<0 || static_cast<std::size_t>(id)>=handles_.size() || !handles_[id])
                throw std::invalid_argument("Unknown or inactive point ID");
        try {
            for (int id:remove_ids) {
                const auto h=*handles_[id];
                auto entry=buckets_.find(h);
                if (entry==buckets_.end() || !entry->second.erase(id))
                    throw std::runtime_error("Internal point ID mapping is inconsistent");
                if (entry->second.empty()) {
                    buckets_.erase(entry);
                    tree_.remove(h);
                }
                handles_[id].reset();
            }
        } catch (...) {
            valid_=false;
            throw;
        }
    }

    Ids triangle(Rows corners)
    {
        require_valid();
        check(corners);
        if (corners.rows()!=3) throw std::invalid_argument("Expected three triangle corners");
        const Point a(corners(0,0),corners(0,1));
        const Point b(corners(1,0),corners(1,1));
        const Point c(corners(2,0),corners(2,1));
        if (CGAL::collinear(a,b,c))
            throw std::invalid_argument("Triangle corners must not be collinear");
        std::vector<Handle> found;
        try {
            // CGAL 的原生范围查询可能临时插入圆心；不能与更新并发。
            tree_.range_search(a,b,c,std::back_inserter(found));
        } catch (...) {
            valid_=false;
            throw;
        }
        return collect(found);
    }

    Ids box(Rows corners)
    {
        require_valid();
        check(corners);
        if (corners.rows()!=2 || corners(0,0)>=corners(1,0) || corners(0,1)>=corners(1,1))
            throw std::invalid_argument("Expected strictly ordered rectangle minimum and maximum corners");
        const Point a(corners(0,0),corners(1,1));
        const Point b(corners(0,0),corners(0,1));
        const Point c(corners(1,0),corners(0,1));
        const Point d(corners(1,0),corners(1,1));
        std::vector<Handle> found;
        try {
            tree_.range_search(a,b,c,d,std::back_inserter(found));
        } catch (...) {
            valid_=false;
            throw;
        }
        return collect(found);
    }
};
}

NB_MODULE(_planar_point_set,m)
{
    nb::class_<PlanarPointSet>(m,"PlanarPointSet")
        .def(nb::init<Rows>(),"points"_a)
        .def("insert",&PlanarPointSet::insert,"points"_a)
        .def("remove",&PlanarPointSet::remove,"ids"_a)
        .def("get_points_in_triangle",&PlanarPointSet::triangle,"corners"_a)
        .def("get_points_in_box",&PlanarPointSet::box,"corners"_a);
}
