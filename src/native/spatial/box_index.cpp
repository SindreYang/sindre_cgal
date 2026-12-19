// CGAL SearchStructures 分层线段树：为重复点查询寻找包含该点的原始盒。
#include "compas.h"
#include <CGAL/Segment_tree_k.h>
#include <algorithm>
#include <array>
#include <compare>
#include <functional>
#include <iterator>
#include <limits>
#include <list>
#include <memory>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <vector>

namespace {
using Rows = Eigen::Ref<const compas::RowMatrixXd>;
using Indices = Eigen::VectorXi;
constexpr auto max_id=(std::numeric_limits<int>::max)();

// 把点扩展为两个连续有序标记之间的非空窗口。精确区分端点包含，
// 不用 nextafter，也不把很近但不同的浮点坐标合并。
struct Key {
    double value=0.;
    unsigned char mark=0;
    auto operator<=>(const Key&) const = default;
};

template<int D> struct Box {
    std::array<Key,D> lo,hi;
    int row=-1;
};

template<int D> struct Traits {
    using Interval = const Box<D>*;
    using Key = std::array<::Key,D>;
    using Key_1=::Key; using Key_2=::Key; using Key_3=::Key; using Key_4=::Key;

    template<int Axis> struct Low {
        ::Key operator()(Interval x) const { return x->lo[Axis]; }
    };
    template<int Axis> struct High {
        ::Key operator()(Interval x) const { return x->hi[Axis]; }
    };
    template<int Axis> struct Axis_key {
        ::Key operator()(const Key& x) const { return x[Axis]; }
    };
    using low_1=Low<0>; using low_2=Low<1>; using low_3=Low<2>; using low_4=Low<3>;
    using high_1=High<0>; using high_2=High<1>; using high_3=High<2>; using high_4=High<3>;
    using key_1=Axis_key<0>; using key_2=Axis_key<1>; using key_3=Axis_key<2>; using key_4=Axis_key<3>;
    using compare_1=std::less<::Key>; using compare_2=compare_1;
    using compare_3=compare_1; using compare_4=compare_1;
};

class IndexBase {
public:
    virtual ~IndexBase()=default;
    virtual void query(Rows points, Eigen::Index row, std::vector<int>& ids)=0;
};

template<int D> class TreeIndex final : public IndexBase {
    using Native = std::conditional_t<D==2,CGAL::Segment_tree_2<Traits<D>>,
        std::conditional_t<D==3,CGAL::Segment_tree_3<Traits<D>>,CGAL::Segment_tree_4<Traits<D>>>>;
    std::vector<Box<D>> boxes_;
    std::unique_ptr<Native> index_;
    std::vector<const Box<D>*> found_;

public:
    TreeIndex(Rows boxes,bool closed)
    {
        boxes_.reserve(boxes.rows());
        for (Eigen::Index i=0;i<boxes.rows();++i) {
            Box<D> box;
            box.row=static_cast<int>(i);
            bool empty=false;
            for (int d=0;d<D;++d) {
                const double low=boxes(i,d), high=boxes(i,D+d);
                if (low>high) throw std::invalid_argument("A box minimum exceeds its maximum");
                if (!closed && low==high) empty=true;
                box.lo[d]=Key{low,0};
                box.hi[d]=Key{high,static_cast<unsigned char>(closed?3:0)};
            }
            if (!empty) boxes_.push_back(box);
        }
        if (!boxes_.empty()) {
            std::list<const Box<D>*> items;
            for (const auto& b:boxes_) items.push_back(&b);
            index_=std::make_unique<Native>();
            if (!index_->make_tree(items.begin(),items.end()))
                throw std::runtime_error("CGAL could not construct the box segment tree");
        }
    }

    void query(Rows points,Eigen::Index row,std::vector<int>& ids) override
    {
        ids.clear();
        if (!index_) return;
        Box<D> window;
        for (int d=0;d<D;++d) {
            window.lo[d]=Key{points(row,d),1};
            window.hi[d]=Key{points(row,d),2};
        }
        found_.clear();
        index_->enclosing_query(&window,std::back_inserter(found_));
        for (const auto* hit:found_) ids.push_back(hit->row);
        std::sort(ids.begin(),ids.end());
        ids.erase(std::unique(ids.begin(),ids.end()),ids.end());
    }
};

class BoxIndex {
    int dim_;
    std::unique_ptr<IndexBase> tree_;

public:
    BoxIndex(Rows boxes,bool closed) : dim_(0)
    {
        // CGAL 构树计算需要 4*N+1 在带符号 int 范围内。
        if (!boxes.allFinite() || boxes.rows()>(max_id-1)/4)
            throw std::invalid_argument("Expected finite bounds within CGAL tree capacity");
        switch (boxes.cols()) {
        case 4: dim_=2; tree_=std::make_unique<TreeIndex<2>>(boxes,closed); break;
        case 6: dim_=3; tree_=std::make_unique<TreeIndex<3>>(boxes,closed); break;
        case 8: dim_=4; tree_=std::make_unique<TreeIndex<4>>(boxes,closed); break;
        default: throw std::invalid_argument("Expected 2D, 3D, or 4D box bounds");
        }
    }

    std::tuple<Indices,Indices> get_containing(Rows points)
    {
        if (points.cols()!=dim_ || !points.allFinite() || points.rows()>=max_id)
            throw std::invalid_argument("Expected finite matching point coordinates within int32 capacity");
        Indices offsets(points.rows()+1);
        offsets(0)=0;
        std::vector<int> ids,flat;
        for (Eigen::Index i=0;i<points.rows();++i) {
            tree_->query(points,i,ids);
            if (ids.size()>static_cast<std::size_t>(max_id)-flat.size())
                throw std::overflow_error("Too many box hits for int32 offsets");
            flat.insert(flat.end(),ids.begin(),ids.end());
            offsets(i+1)=static_cast<int>(flat.size());
        }
        Indices hits(flat.size());
        if (!flat.empty()) std::copy(flat.begin(),flat.end(),hits.data());
        return {std::move(offsets),std::move(hits)};
    }
};
}

NB_MODULE(_box_index,m)
{
    nb::class_<BoxIndex>(m,"BoxIndex")
        .def(nb::init<Rows,bool>(),"boxes"_a,"closed"_a)
        .def("get_containing",&BoxIndex::get_containing,"points"_a);
}
