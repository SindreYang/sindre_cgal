// 原生二维加权正则邻域坐标、排除自身和梯度拟合。
#include "regular_sites_2.h"
#include "neighbor_output_2.h"
#include <CGAL/regular_neighbor_coordinates_2.h>

namespace {
using namespace planar_regular;
using neighbor_modes::CSR;
using neighbor_modes::FT;
using Raw=std::pair<Graph::Vertex_handle,FT>;

class RegularNeighbor2 {
    Sites sites_;
    std::vector<Graph::Vertex_handle> visible_;

    bool noninterior(int row) const
    {
        return visible_[row]==Graph::Vertex_handle() ||
            sites_.graph.is_edge(visible_[row],sites_.graph.infinite_vertex());
    }

public:
    RegularNeighbor2(Rows points,Weights weights) : sites_(points,weights),visible_(points.rows())
    {
        if (sites_.graph.dimension()!=2)
            throw std::invalid_argument("Regular neighbor coordinates require a visible two-dimensional triangulation");
        for (auto v=sites_.graph.finite_vertices_begin();v!=sites_.graph.finite_vertices_end();++v)
            visible_[sites_.id(v->point())]=v;
    }

    auto weights(Rows queries,Weights weights) const
    {
        Sites::check(queries);
        if (queries.rows()!=weights.size() || !weights.allFinite())
            throw std::invalid_argument("Expected one finite query weight per point");
        CSR out(queries.rows());
        std::vector<Raw> raw;
        std::vector<std::pair<int,FT>> entries;
        for (Eigen::Index i=0;i<queries.rows();++i) {
            const Weighted p(Point(queries(i,0),queries(i,1)),FT(weights[i]));
            entries.clear();raw.clear();
            const auto res=CGAL::regular_neighbor_coordinates_2(sites_.graph,p,std::back_inserter(raw),
                                                               CGAL::Identity<Raw>());
            if (res.third) for (const auto& [v,w]:raw) entries.emplace_back(sites_.id(v->point()),w);
            out.append(i,entries,res.second);
        }
        return out.finish();
    }

    auto leave(Eigen::Ref<const Eigen::VectorXi> indices) const
    {
        CSR out(indices.size());
        std::vector<Raw> raw;
        std::vector<std::pair<int,FT>> entries;
        for (Eigen::Index i=0;i<indices.size();++i) {
            const int id=indices[i];
            if (id<0 || static_cast<std::size_t>(id)>=visible_.size())
                throw std::invalid_argument("Regular neighbor site index out of range");
            entries.clear();raw.clear();
            if (noninterior(id)) out.append(i,entries,FT(0));
            else {
                const auto res=CGAL::regular_neighbor_coordinates_2(sites_.graph,visible_[id],
                    std::back_inserter(raw),CGAL::Identity<Raw>());
                if (res.third) for (const auto& [v,w]:raw) entries.emplace_back(sites_.id(v->point()),w);
                out.append(i,entries,res.second);
            }
        }
        return out.finish();
    }

    compas::RowMatrixXd gradients(Weights data) const
    {
        if (data.size()!=visible_.size() || !data.allFinite())
            throw std::invalid_argument("Expected one finite value per weighted site");
        compas::RowMatrixXd out=compas::RowMatrixXd::Constant(data.size(),2,
                                    std::numeric_limits<double>::quiet_NaN());
        for (int i=0;i<data.size();++i) {
            if (noninterior(i)) continue;
            std::vector<Raw> raw;
            const auto res=CGAL::regular_neighbor_coordinates_2(sites_.graph,visible_[i],
                std::back_inserter(raw),CGAL::Identity<Raw>());
            if (!res.third) continue;
            std::map<Point,FT> samples;
            std::vector<neighbor_modes::Pair> entries;
            for (const auto& [v,w]:raw) if (w>0) {
                entries.emplace_back(v->point().point(),w);
                samples.emplace(v->point().point(),FT(data[sites_.id(v->point())]));
            }
            const auto value=[&](const Point& q){return std::make_pair(samples.at(q),true);};
            const auto result=neighbor_modes::gradient(entries,res.second,visible_[i]->point().point(),FT(data[i]),value);
            if (result) out.row(i)<<neighbor_modes::finite(result->x()),neighbor_modes::finite(result->y());
        }
        return out;
    }
};
}

NB_MODULE(_regular_neighbor_2,m)
{
    nb::class_<RegularNeighbor2>(m,"RegularNeighbor2")
        .def(nb::init<Rows,Weights>(),"sites"_a,"site_weights"_a)
        .def("get_weights",&RegularNeighbor2::weights,"queries"_a,"query_weights"_a)
        .def("get_leave_site_weights",&RegularNeighbor2::leave,"ids"_a)
        .def("fit_gradients",&RegularNeighbor2::gradients,"values"_a);
}
