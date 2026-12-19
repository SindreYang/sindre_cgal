// Static half-open CGAL Range_tree_d and Segment_tree_d combinations.
#include "compas.h"
#include <CGAL/Range_tree_d.h>
#include <CGAL/Segment_tree_d.h>
#include <algorithm>
#include <array>
#include <list>
#include <memory>
#include <mutex>

namespace {
using M=compas::RowMatrixXd;
using I=Eigen::VectorXi;
using V=Eigen::VectorXd;
using Coordinates=std::array<double,3>;
struct Item {
    Coordinates low{},high{};
    int row=-1;
};
struct Window {
    Coordinates low{},high{};
};
using Tree=CGAL::Tree_base<Item,Window>;
using Anchor=CGAL::Tree_anchor<Item,Window>;

template<int A> struct Point_axis {
    using Key=double;
    Key get_key(const Item& obj) const {return obj.low[A];}
    Key get_left(const Window& win) const {return win.low[A];}
    Key get_right(const Window& win) const {return win.high[A];}
    static bool comp(const Key& a,const Key& b){return a<b;}
    static bool key_comp(const Item& a,const Item& b){return a.low[A]<b.low[A];}
};

template<int A> struct Segment_axis {
    using Key=double;
    Key get_left(const Item& obj) const {return obj.low[A];}
    Key get_right(const Item& obj) const {return obj.high[A];}
    Key get_left_win(const Window& win) const {return win.low[A];}
    Key get_right_win(const Window& win) const {return win.high[A];}
    static bool comp(const Key& a,const Key& b){return a<b;}
};

template<int A>
std::unique_ptr<Tree> layer(bool segment,const Tree& subtree)
{
    if (segment) return std::make_unique<CGAL::Segment_tree_d<Item,Window,Segment_axis<A>>>(subtree);
    return std::make_unique<CGAL::Range_tree_d<Item,Window,Point_axis<A>>>(subtree);
}

class Index {
    const int dimensions_;
    std::array<bool,3> segment_{};
    // Upstream Tree_anchor::clone returns the same nonowning anchor pointer.
    // Anchor must outlive all prototypes, sublayers and their destructors.
    Anchor anchor_;
    std::unique_ptr<Tree> root_;
    std::vector<Item> data_;
    std::mutex mutex_;

    void add_layer(int axis,bool segment)
    {
        const Tree& sub=root_?*root_:static_cast<const Tree&>(anchor_);
        std::unique_ptr<Tree> next;
        switch(axis) {
            case 0: next=layer<0>(segment,sub); break;
            case 1: next=layer<1>(segment,sub); break;
            case 2: next=layer<2>(segment,sub); break;
            default: throw std::logic_error("Invalid orthogonal axis");
        }
        root_=std::move(next);
    }

    bool matches(const Item& item,const Window& w,bool enclosing) const
    {
        for (int a=0;a<dimensions_;++a) {
            if (!segment_[a]) {
                if (item.low[a]<w.low[a] || !(item.low[a]<w.high[a])) return false;
            } else if (enclosing) {
                if (item.low[a]>w.low[a] || item.high[a]<w.high[a]) return false;
            } else {
                if (!(item.low[a]<w.high[a] && w.low[a]<item.high[a])) return false;
            }
        }
        return true;
    }

public:
    Index(const M& low,const M& high,const I& segments)
        : dimensions_(static_cast<int>(low.cols()))
    {
        if (low.cols()<1 || low.cols()>3 || low.rows()!=high.rows() || low.cols()!=high.cols() ||
            segments.size()!=low.cols() || !low.allFinite() || !high.allFinite())
            throw std::invalid_argument("Expected matching finite NxD bounds with dimension 1..3");
        int n_segments=0;
        for (int a=0;a<dimensions_;++a) {
            if (segments(a)!=0 && segments(a)!=1) throw std::invalid_argument("Invalid axis type");
            segment_[a]=segments(a)!=0;
            if (segment_[a]) ++n_segments;
        }

        // Nested canonical subtrees can duplicate an interval in O(log N)
        // nodes per dimension. Avoid silently building an unbounded index.
        const auto limit=n_segments? (dimensions_==1? 7000 : dimensions_==2? 4000 : 1000)
                                   : (dimensions_==1? 20000 : 5000);
        if (low.rows()>limit) throw std::invalid_argument("Orthogonal index exceeds the bounded layer budget");
        data_.reserve(low.rows());
        for (int row=0;row<low.rows();++row) {
            Item item{};
            item.row=row;
            for (int a=0;a<dimensions_;++a) {
                item.low[a]=low(row,a); item.high[a]=high(row,a);
                if (segment_[a]? !(item.low[a]<item.high[a]) : item.low[a]!=item.high[a])
                    throw std::invalid_argument("Point bounds must coincide and interval bounds must have positive width");
            }
            data_.push_back(item);
        }

        // Range_tree_d dispatches its leaf's is_inside to the sublayer.
        // Putting a Segment_tree_d beneath that test would check containment
        // where intersection is wanted. Segment layers precede all points.
        for (int a=dimensions_-1;a>=0;--a) if (!segment_[a]) add_layer(a,false);
        for (int a=dimensions_-1;a>=0;--a) if (segment_[a]) add_layer(a,true);
        std::list<Item> input(data_.begin(),data_.end());
        if (!root_->make_tree(input.begin(),input.end()) || !root_->is_valid())
            throw std::runtime_error("CGAL could not build a valid orthogonal index");
    }

    I query(const V& lo,const V& hi,bool enclosing)
    {
        if (lo.size()!=dimensions_ || hi.size()!=dimensions_ ||
            !lo.allFinite() || !hi.allFinite() || (lo.array()>hi.array()).any())
            throw std::invalid_argument("Expected ordered and finite orthogonal query bounds");
        if (data_.empty() || (lo.array()==hi.array()).any()) return I(0);
        Window win{};
        for (int a=0;a<dimensions_;++a) {
            win.low[a]=lo(a);
            win.high[a]=hi(a);
        }
        std::list<Item> found;
        {
            std::lock_guard guard(mutex_);
            if (enclosing) root_->enclosing_query(win,std::back_inserter(found));
            else root_->window_query(win,std::back_inserter(found));
        }
        std::vector<int> indices;
        indices.reserve(found.size());
        for (const auto& hit:found) {
            if (hit.row<0 || static_cast<std::size_t>(hit.row)>=data_.size())
                throw std::runtime_error("CGAL returned an unknown orthogonal search ID");
            if (matches(data_[hit.row],win,enclosing)) indices.push_back(hit.row);
        }
        std::sort(indices.begin(),indices.end());
        indices.erase(std::unique(indices.begin(),indices.end()),indices.end());
        I result(indices.size());
        for (std::size_t i=0;i<indices.size();++i) result(i)=indices[i];
        return result;
    }
};
}

NB_MODULE(_orthogonal_search,m)
{
    nb::class_<Index>(m,"Index")
        .def(nb::init<const M&,const M&,const I&>(),"lower"_a,"upper"_a,"segment_axes"_a,
             nb::call_guard<nb::gil_scoped_release>())
        .def("query",&Index::query,"lower"_a,"upper"_a,"enclosing"_a,
             nb::call_guard<nb::gil_scoped_release>());
}
