// CGAL Interval_skip_list：复用一维区间索引，按查询点返回原行号。
#include "compas.h"
#include <CGAL/Interval_skip_list.h>
#include <CGAL/Interval_skip_list_interval.h>
#include <algorithm>
#include <compare>
#include <iterator>
#include <limits>
#include <optional>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {
using Bounds = compas::RowMatrixXd;
using Flags = compas::RowMatrixXi;
using Ints = Eigen::VectorXi;
using Rows = Eigen::Ref<const Bounds>;
using Closure = Eigen::Ref<const Flags>;

// 利用有序端点标记表达开放边界，不通过浮点加减移动原坐标。
// (x,-1) < (x,0) < (x,+1)，实际查询点始终使用中间的键。
struct Key {
    double x=0;
    int side=0;
    auto operator<=>(const Key&) const = default;
};

struct Interval : CGAL::Interval_skip_list_interval<Key> {
    using Base = CGAL::Interval_skip_list_interval<Key>;
    int row;
    Interval(Key low,Key high,int id) : Base(low,high),row(id) {}
    bool operator==(const Interval& other) const { return row==other.row; }
    bool operator!=(const Interval& other) const { return row!=other.row; }
};

constexpr int max_int=(std::numeric_limits<int>::max)();

class IntervalIndex {
    struct Entry {
        std::optional<Interval> interval;
        bool active=true;
    };
    CGAL::Interval_skip_list<Interval> tree_;
    std::vector<Entry> entries_;
    bool valid_=true;

    void require_valid() const {
        if (!valid_) throw std::runtime_error("Interval index must be rebuilt after a failed native update");
    }

public:
    IntervalIndex(Rows intervals,Closure closed) { insert(intervals,closed); }
    IntervalIndex(const IntervalIndex&)=delete;
    IntervalIndex& operator=(const IntervalIndex&)=delete;

    Ints insert(Rows intervals,Closure closed)
    {
        require_valid();
        if (intervals.cols()!=2 || closed.cols()!=2 || intervals.rows()!=closed.rows()
            || static_cast<std::size_t>(intervals.rows())>max_int/2-entries_.size() || !intervals.allFinite()
            || (intervals.col(0).array()>intervals.col(1).array()).any()
            || (closed.array()<0).any() || (closed.array()>1).any())
            throw std::invalid_argument("Expected finite (N,2) ordered interval endpoints and closure flags");
        Ints ids(intervals.rows());
        // 先验证完整批次。原始/新分配行号从不复用，删除不会移动其他标签。
        try {
            for (Eigen::Index row=0;row<intervals.rows();++row) {
                Key low{intervals(row,0),closed(row,0)?0:1};
                Key high{intervals(row,1),closed(row,1)?0:-1};
                ids(row)=static_cast<int>(entries_.size());
                entries_.emplace_back();
                if (low<=high) {
                    entries_.back().interval.emplace(low,high,ids(row));
                    tree_.insert(*entries_.back().interval);
                }
            }
        } catch (...) {
            valid_=false;  // 原生失败后不继续使用可能部分更新的树。
            throw;
        }
        return ids;
    }

    void remove(const Ints& ids)
    {
        require_valid();
        if (!ids.size()) return;
        std::vector<int> ordered(ids.data(),ids.data()+ids.size());
        std::sort(ordered.begin(),ordered.end());
        if (std::adjacent_find(ordered.begin(),ordered.end())!=ordered.end())
            throw std::invalid_argument("Duplicate interval ID in remove batch");
        for (int id:ordered)
            if (id<0 || static_cast<std::size_t>(id)>=entries_.size() || !entries_[id].active)
                throw std::invalid_argument("Unknown or inactive interval ID");
        try {
            for (int id:ordered) {
                auto& entry=entries_[id];
                if (entry.interval && !tree_.remove(*entry.interval))
                    throw std::runtime_error("CGAL could not remove a known interval");
                entry.interval.reset();
                entry.active=false;
            }
        } catch (...) {
            valid_=false;
            throw;
        }
    }

    std::tuple<Ints,Ints> query(const Eigen::VectorXd& points)
    {
        require_valid();
        if (!points.allFinite() || points.size()>=max_int)
            throw std::invalid_argument("Expected a finite query vector in the int32 row range");

        Ints offsets(points.size()+1);
        offsets(0)=0;
        std::vector<Interval> hit;
        std::vector<int> flattened;
        for (Eigen::Index i=0;i<points.size();++i) {
            hit.clear();
            tree_.find_intervals(Key{points(i),0},std::back_inserter(hit));
            std::sort(hit.begin(),hit.end(),[](const Interval& a,const Interval& b) { return a.row<b.row; });
            hit.erase(std::unique(hit.begin(),hit.end()),hit.end());
            if (hit.size()>static_cast<std::size_t>(max_int)-flattened.size())
                throw std::overflow_error("Too many interval hits for int32 offsets");
            for (const auto& item:hit) flattened.push_back(item.row);
            offsets(i+1)=static_cast<int>(flattened.size());
        }
        Ints ids(flattened.size());
        if (!flattened.empty()) std::copy(flattened.begin(),flattened.end(),ids.data());
        return {std::move(offsets),std::move(ids)};
    }
};
}

NB_MODULE(_interval_index,m)
{
    nb::class_<IntervalIndex>(m,"IntervalIndex")
        .def(nb::init<Rows,Closure>(),"intervals"_a,"closed"_a)
        .def("query",&IntervalIndex::query,"points"_a)
        .def("insert",&IntervalIndex::insert,"intervals"_a,"closed"_a)
        .def("remove",&IntervalIndex::remove,"ids"_a);
}
