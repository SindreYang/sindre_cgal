// CGAL Point_set_2：动态二维点集的闭域、点位与近邻查询。
#include "compas.h"
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Point_set_2.h>
#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <tuple>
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
    static Point query(Rows rows)
    {
        check(rows);
        if (rows.rows()!=1) throw std::invalid_argument("Expected one 2D query point");
        return Point(rows(0,0),rows(0,1));
    }

    Handle site(int id) const
    {
        if (id<0 || static_cast<std::size_t>(id)>=handles_.size() || !handles_[id])
            throw std::invalid_argument("Unknown or inactive point ID");
        return *handles_[id];
    }

    std::tuple<Ids,Ids> group(const std::vector<Handle>& found) const
    {
        Ids offsets(found.size()+1);
        offsets[0]=0;
        std::vector<int> values;
        for (std::size_t i=0;i<found.size();++i) {
            const auto& aliases=buckets_.at(found[i]);
            if (aliases.size()>static_cast<std::size_t>(max_int)-values.size())
                throw std::overflow_error("Too many planar point references");
            values.insert(values.end(),aliases.begin(),aliases.end());
            offsets[i+1]=static_cast<int>(values.size());
        }
        Ids ids(values.size());
        std::copy(values.begin(),values.end(),ids.data());
        return {std::move(offsets),std::move(ids)};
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

    Ids circle(Rows center,double radius)
    {
        require_valid();
        const auto p=query(center);
        if (!std::isfinite(radius) || radius<0)
            throw std::invalid_argument("Expected a finite nonnegative circle radius");
        if (radius==0) return lookup(center);
        const K::FT r(radius);
        std::vector<Handle> found;
        try {
            tree_.range_search(K::Circle_2(p,r*r),std::back_inserter(found));
        } catch (...) {
            valid_=false;
            throw;
        }
        return collect(found);
    }

    Ids lookup(Rows point) const
    {
        require_valid();
        const auto h=tree_.lookup(query(point));
        return h==Handle() ? Ids(0) : collect({h});
    }

    Ids nearest_point(Rows point)
    {
        require_valid();
        const auto h=tree_.nearest_neighbor(query(point));
        return h==Handle() ? Ids(0) : collect({h});
    }

    Ids nearest_site(int id) const
    {
        require_valid();
        const auto h=tree_.nearest_neighbor(site(id));
        return h==Handle() ? Ids(0) : collect({h});
    }

    std::tuple<Ids,Ids> nearest_points(Rows point,int k)
    {
        require_valid();
        const auto p=query(point);
        if (k<0) throw std::invalid_argument("k must be nonnegative");
        std::vector<Handle> found;
        try {
            tree_.nearest_neighbors(p,static_cast<Tree::size_type>(k),std::back_inserter(found));
        } catch (...) {
            // 原生查询可临时插入点，异常时不能假定树状态未变。
            valid_=false;
            throw;
        }
        return group(found);
    }

    std::tuple<Ids,Ids> nearest_sites(int id,int k)
    {
        require_valid();
        const auto h=site(id);
        if (k<0) throw std::invalid_argument("k must be nonnegative");
        std::vector<Handle> found;
        tree_.nearest_neighbors(h,static_cast<Tree::size_type>(k),std::back_inserter(found));
        return group(found);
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
        .def("get_points_in_box",&PlanarPointSet::box,"corners"_a)
        .def("get_points_in_circle",&PlanarPointSet::circle,"center"_a,"radius"_a)
        .def("get_point_ids",&PlanarPointSet::lookup,"point"_a)
        .def("get_nearest_point",&PlanarPointSet::nearest_point,"point"_a)
        .def("get_nearest_site",&PlanarPointSet::nearest_site,"point_id"_a)
        .def("get_k_nearest_points",&PlanarPointSet::nearest_points,"point"_a,"k"_a)
        .def("get_k_nearest_sites",&PlanarPointSet::nearest_sites,"point_id"_a,"k"_a);
}
