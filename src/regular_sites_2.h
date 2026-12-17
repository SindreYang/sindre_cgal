// 保留原始二维加权站点的精确 CGAL 正则剖分。
#pragma once
#include "planar_segments.h"
#include <CGAL/Regular_triangulation_2.h>

namespace planar_regular {
using K=planar::Kernel;
using Graph=CGAL::Regular_triangulation_2<K>;
using Point=K::Point_2;
using Weighted=K::Weighted_point_2;
using Rows=Eigen::Ref<const compas::RowMatrixXd>;
using Weights=Eigen::Ref<const Eigen::VectorXd>;
using Keys=std::map<std::pair<Point,K::FT>,int>;

struct Sites {
    Graph graph;
    Keys ids;
    std::vector<Weighted> input;

    static void check(Rows rows)
    {
        if (rows.cols()!=2 || !rows.allFinite() || rows.rows()>=(std::numeric_limits<int>::max)())
            throw std::invalid_argument("Expected finite Nx2 coordinates with int32 row indices");
    }

    Sites(Rows xy,Weights w)
    {
        check(xy);
        if (xy.rows()!=w.rows() || !w.allFinite())
            throw std::invalid_argument("Expected one finite weight per site");
        input.reserve(xy.rows());
        for (Eigen::Index i=0;i<xy.rows();++i) {
            const Point p(xy(i,0),xy(i,1));
            const K::FT weight(w[i]);
            if (!ids.emplace(std::make_pair(p,weight),static_cast<int>(i)).second)
                throw std::invalid_argument("Duplicate weighted sites are not supported");
            input.emplace_back(p,weight);
        }
        graph.insert(input.begin(),input.end());
        if (graph.number_of_vertices()+graph.number_of_hidden_vertices()!=input.size())
            throw std::runtime_error("CGAL did not retain all weighted sites");
    }

    int id(const Weighted& p) const { return ids.at(std::make_pair(p.point(),p.weight())); }
};
}
