// CGAL 平面加性有权 Delaunay 图；查询和边均返回调用方原始站点行号。
#include "compas.h"
#include <CGAL/Apollonius_graph_2.h>
#include <CGAL/Apollonius_graph_filtered_traits_2.h>
#include <CGAL/Simple_cartesian.h>
#include <algorithm>
#include <array>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>

namespace {
using Traits = CGAL::Apollonius_graph_filtered_traits_2<CGAL::Simple_cartesian<double>>;
using Graph = CGAL::Apollonius_graph_2<Traits>;
using Site = Graph::Site_2;
using Point = Graph::Point_2;
using Rows = Eigen::Ref<const compas::RowMatrixXd>;
using Key = std::array<double, 3>;

class ApolloniusGraph2 {
    Graph graph_;
    std::map<Key,int> original_;
    Eigen::VectorXi visible_;
    Eigen::VectorXi hidden_;

    static void validate(Rows rows, int columns)
    {
        if (rows.cols() != columns || !rows.allFinite()
            || rows.rows() > (std::numeric_limits<int>::max)())
            throw std::invalid_argument("Expected finite coordinate rows with int32 indices");
    }

    int row_id(const Site& s) const
    {
        return original_.at({s.point().x(),s.point().y(),s.weight()});
    }

public:
    explicit ApolloniusGraph2(Rows sites)
    {
        validate(sites, 3);
        // 完全相同的站点用最早行号作为代表；被支配的站点不会丢失输入映射。
        for (Eigen::Index i=0; i<sites.rows(); ++i)
            original_.emplace(Key{sites(i,0),sites(i,1),sites(i,2)},static_cast<int>(i));
        // 较大权重优先；减少先插入后被包含的站点。相同半径按原行号稳定排列。
        std::vector<std::pair<Key,int>> entries(original_.begin(), original_.end());
        std::sort(entries.begin(),entries.end(),[](const auto& a,const auto& b) {
            return a.first[2] != b.first[2] ? a.first[2] > b.first[2] : a.second < b.second;
        });
        for (const auto& entry : entries) {
            const auto& s = entry.first;
            graph_.insert(Site(Point(s[0],s[1]),s[2]));
        }

        std::vector<bool> visible(sites.rows(),false);
        visible_.resize(graph_.number_of_vertices());
        Eigen::Index v=0;
        for (auto it=graph_.visible_sites_begin(); it!=graph_.visible_sites_end(); ++it) {
            const int i=row_id(*it);
            visible[i]=true;
            visible_[v++]=i;
        }
        if (v) std::sort(visible_.data(),visible_.data()+v);
        hidden_.resize(sites.rows()-v);
        Eigen::Index h=0;
        for (Eigen::Index i=0; i<sites.rows(); ++i)
            if (!visible[i]) hidden_[h++]=static_cast<int>(i);
    }

    Eigen::VectorXi visible() const { return visible_; }
    Eigen::VectorXi hidden() const { return hidden_; }

    compas::RowMatrixXi edges() const
    {
        std::set<std::pair<int,int>> unique;
        for (auto it=graph_.finite_edges_begin(); it!=graph_.finite_edges_end(); ++it) {
            const auto& [face,i]=*it;
            int a=row_id(face->vertex((i+1)%3)->site());
            int b=row_id(face->vertex((i+2)%3)->site());
            if (a!=b) unique.emplace(std::min(a,b),std::max(a,b));
        }
        compas::RowMatrixXi result(unique.size(),2);
        Eigen::Index i=0;
        for (const auto& [a,b] : unique) result.row(i++) << a,b;
        return result;
    }

    Eigen::VectorXi nearest(Rows queries) const
    {
        validate(queries,2);
        Eigen::VectorXi ids(queries.rows());
        if (!visible_.size()) {
            ids.setConstant(-1);
            return ids;
        }
        Graph::Vertex_handle start;
        for (Eigen::Index i=0;i<queries.rows();++i) {
            const Point p(queries(i,0),queries(i,1));
            start = graph_.nearest_neighbor(p,start);
            ids[i] = row_id(start->site());
        }
        return ids;
    }
};
}

NB_MODULE(_apollonius_graph, m)
{
    nb::class_<ApolloniusGraph2>(m, "ApolloniusGraph2")
        .def(nb::init<Rows>(), "sites"_a)
        .def("get_visible_indices", &ApolloniusGraph2::visible)
        .def("get_hidden_indices", &ApolloniusGraph2::hidden)
        .def("get_edges", &ApolloniusGraph2::edges)
        .def("get_nearest", &ApolloniusGraph2::nearest, "queries"_a);
}
