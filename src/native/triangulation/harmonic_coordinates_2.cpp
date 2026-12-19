// 原生受限 Delaunay 域及有限元调和坐标，保留离散网格和稀疏求解状态。
#include "compas.h"
#include <CGAL/Barycentric_coordinates_2/Delaunay_domain_2.h>
#include <CGAL/Barycentric_coordinates_2/Harmonic_coordinates_2.h>
#include <CGAL/Barycentric_coordinates_2/boundary_coordinates_2.h>
#include <CGAL/Polygon_2_algorithms.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <set>
#include <tuple>
#include <vector>

namespace {
namespace BC=CGAL::Barycentric_coordinates;
using K=compas::Kernel;
using Point=K::Point_2;
using Ring=std::vector<Point>;
using Chart=CGAL::Barycentric_coordinates::Delaunay_domain_2<Ring,K>;
using Solver=CGAL::Barycentric_coordinates::Harmonic_coordinates_2<Ring,Chart,K>;
using Matrix=compas::RowMatrixXd;
using Rows=Eigen::Ref<const Matrix>;
using Ids=Eigen::Ref<const Eigen::VectorXi>;
constexpr std::size_t maximum_rows=200000;
constexpr std::size_t maximum_weights=20000000;

Ring polygon(Rows xy,double step)
{
    if (xy.cols()!=2 || xy.rows()<3 || !xy.allFinite() ||
        !std::isfinite(step) || !(step>0))
        throw std::invalid_argument("Expected a finite simple polygon and a positive finite max_edge_length");
    const auto extent=(xy.colwise().maxCoeff()-xy.colwise().minCoeff()).maxCoeff();
    if (!std::isfinite(extent) || !(extent>0) || extent/step>512 ||
        static_cast<std::size_t>(xy.rows())>maximum_rows)
        throw std::invalid_argument("Harmonic domain resolution exceeds its supported range");
    Ring ring;
    ring.reserve(xy.rows());
    for (Eigen::Index i=0;i<xy.rows();++i) ring.emplace_back(xy(i,0),xy(i,1));
    if (std::set<Point>(ring.begin(),ring.end()).size()!=ring.size() ||
        !CGAL::is_simple_2(ring.begin(),ring.end(),K()) ||
        CGAL::orientation_2(ring.begin(),ring.end(),K())==CGAL::COLLINEAR)
        throw std::invalid_argument("Harmonic domain requires a simple nonzero-area polygon");
    return ring;
}

class Harmonic2 {
    Ring polygon_;
    Chart chart_;
    std::unique_ptr<Solver> solve_;

    void prepare()
    {
        if (solve_) return;
        const auto n=chart_.number_of_vertices();
        if (n>maximum_weights/polygon_.size())
            throw std::overflow_error("Harmonic solver matrix exceeds its supported range");
        bool interior=false;
        for (std::size_t i=0;i<n && !interior;++i) interior=!chart_.is_on_boundary(i);
        if (!interior) throw std::invalid_argument("Harmonic domain has no interior nodes; choose a smaller max_edge_length");
        auto result=std::make_unique<Solver>(polygon_,chart_);
        result->compute();
        solve_=std::move(result);
    }

    void store(Matrix& result,Eigen::Index i,const std::vector<double>& row) const
    {
        if (row.size()!=polygon_.size())
            throw std::runtime_error("CGAL returned an incomplete harmonic coordinate row");
        for (std::size_t j=0;j<row.size();++j) result(i,j)=row[j];
        if (!result.row(i).allFinite() || std::abs(result.row(i).sum()-1.)>1e-7)
            throw std::runtime_error("CGAL returned unstable harmonic coordinates");
    }

public:
    Harmonic2(Rows xy,double step)
        : polygon_(polygon(xy,step)),chart_(polygon_)
    {
        chart_.create(step,std::vector<Point>{});
        if (chart_.number_of_vertices()>maximum_rows)
            throw std::overflow_error("Delaunay domain vertex count exceeds its supported range");
    }

    auto geometry() const
    {
        const auto n=chart_.number_of_vertices();
        Matrix vertices(n,2);
        Eigen::VectorXi boundary(n);
        for (std::size_t i=0;i<n;++i) {
            const auto& p=chart_.vertex(i);
            vertices.row(i)<<p.x(),p.y();
            boundary[i]=chart_.is_on_boundary(i) ? 1 : 0;
        }

        std::vector<Point> centers;
        chart_.barycenters(std::back_inserter(centers));
        compas::RowMatrixXi faces(centers.size(),3);
        std::set<std::array<std::size_t,3>> distinct;
        std::vector<std::size_t> face;
        for (std::size_t i=0;i<centers.size();++i) {
            chart_.locate(centers[i],face);
            if (face.size()!=3) throw std::runtime_error("CGAL could not locate an interior domain face");
            std::array<std::size_t,3> key{{face[0],face[1],face[2]}};
            std::sort(key.begin(),key.end());
            if (!distinct.insert(key).second)
                throw std::runtime_error("Distinct domain triangles coincide at the native construction precision");
            faces.row(i)<<static_cast<int>(face[0]),static_cast<int>(face[1]),static_cast<int>(face[2]);
        }
        return std::make_tuple(std::move(vertices),std::move(faces),std::move(boundary));
    }

    Matrix evaluate(Rows xy)
    {
        if (xy.cols()!=2 || !xy.allFinite() || xy.rows()>maximum_weights/polygon_.size())
            throw std::invalid_argument("Expected finite Qx2 harmonic queries within output bounds");
        Matrix out(xy.rows(),polygon_.size());
        std::vector<double> row;
        row.reserve(polygon_.size());
        for (Eigen::Index i=0;i<xy.rows();++i) {
            const Point q(xy(i,0),xy(i,1));
            const auto side=CGAL::bounded_side_2(polygon_.begin(),polygon_.end(),q,K());
            if (side==CGAL::ON_UNBOUNDED_SIDE) {
                out.row(i).setConstant(std::numeric_limits<double>::quiet_NaN());
                continue;
            }
            row.clear();
            if (side==CGAL::ON_BOUNDARY) {
                if (!BC::boundary_coordinates_2(polygon_,q,std::back_inserter(row)).second)
                    throw std::runtime_error("Native harmonic boundary coordinates could not be evaluated");
            } else {
                prepare();
                (*solve_)(q,std::back_inserter(row));
            }
            store(out,i,row);
        }
        return out;
    }

    Matrix node_weights(Ids ids)
    {
        if (ids.size()>maximum_weights/polygon_.size())
            throw std::overflow_error("Harmonic node weight result exceeds its supported range");
        for (int id:ids)
            if (id<0 || static_cast<std::size_t>(id)>=chart_.number_of_vertices())
                throw std::invalid_argument("Harmonic node index out of range");
        Matrix out(ids.size(),polygon_.size());
        if (ids.size()==0) return out;
        prepare();
        std::vector<double> row;
        row.reserve(polygon_.size());
        for (Eigen::Index i=0;i<ids.size();++i) {
            row.clear();
            (*solve_)(static_cast<std::size_t>(ids[i]),std::back_inserter(row));
            store(out,i,row);
        }
        return out;
    }

    Matrix all_node_weights()
    {
        prepare();
        std::vector<std::vector<double>> rows;
        rows.reserve(chart_.number_of_vertices());
        (*solve_)(std::back_inserter(rows));
        if (rows.size()!=chart_.number_of_vertices())
            throw std::runtime_error("CGAL did not produce all harmonic node weights");
        Matrix out(rows.size(),polygon_.size());
        for (std::size_t i=0;i<rows.size();++i) store(out,static_cast<Eigen::Index>(i),rows[i]);
        return out;
    }
};
}

NB_MODULE(_harmonic_coordinates_2,m)
{
    nb::class_<Harmonic2>(m,"HarmonicCoordinates2")
        .def(nb::init<Rows,double>(),"polygon"_a,"max_edge_length"_a)
        .def("get_delaunay_domain",&Harmonic2::geometry)
        .def("get_weights",&Harmonic2::evaluate,"queries"_a)
        .def("get_node_weights",&Harmonic2::node_weights,"indices"_a)
        .def("get_all_node_weights",&Harmonic2::all_node_weights);
}
