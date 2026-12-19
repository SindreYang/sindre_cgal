// 原生精确二维线性正则集合：保留无界分量、原生集合关系及范围运算。
#include "planar_region.h"
#include "planar_segments.h"
#include <CGAL/Polygon_set_2.h>
#include <CGAL/connect_holes.h>
#include <iterator>
#include <list>

namespace {
using namespace planar;
using Set=CGAL::Polygon_set_2<Kernel>;

Region read_component(nb::iterable rows)
{
    RegionRows coordinates;
    for (const auto row:rows) coordinates.push_back(nb::cast<Matrix>(row));
    return read_region(coordinates);
}

std::vector<Region> input_components(nb::iterable components)
{
    std::vector<Region> result;
    for (const auto component:components)
        result.push_back(read_component(nb::cast<nb::iterable>(component)));
    return result;
}

nb::list output_component(const Region& component)
{
    nb::list out;
    if (component.is_unbounded()) out.append(nb::none());
    else out.append(nb::cast(write_ring(component.outer_boundary())));
    for (auto h=component.holes_begin();h!=component.holes_end();++h)
        out.append(nb::cast(write_ring(*h)));
    return out;
}

Point query_point(const Matrix& rows)
{
    if (rows.rows()!=1 || rows.cols()!=2 || !rows.allFinite())
        throw std::invalid_argument("Expected one finite XY set query");
    return Point(rows(0,0),rows(0,1));
}

class PlanarPolygonSet {
    Set set_;
public:
    PlanarPolygonSet(nb::iterable components,int aggregate)
    {
        const auto values=input_components(components);
        if (aggregate==0) {
            if (!values.empty()) set_.join(values.begin(),values.end());
        } else if (aggregate==1) {
            set_.complement(); // CGAL 范围交也会与当前原生集合相交，空集不是恒等元。
            if (!values.empty()) set_.intersection(values.begin(),values.end());
        } else if (aggregate==2) {
            if (!values.empty()) set_.symmetric_difference(values.begin(),values.end());
        } else throw std::invalid_argument("Unknown native polygon range operation");
    }

    void apply(const PlanarPolygonSet& rhs,int operation)
    {
        if (operation<0 || operation>3) throw std::invalid_argument("Unknown polygon set operation");
        if (this==&rhs) {
            if (operation==2 || operation==3) set_.clear();
            return;
        }
        if (operation==0) set_.join(rhs.set_);
        if (operation==1) set_.intersection(rhs.set_);
        if (operation==2) set_.difference(rhs.set_);
        if (operation==3) set_.symmetric_difference(rhs.set_);
    }

    void insert_disjoint(nb::iterable component)
    {
        const auto value=read_component(component);
        if (set_.oriented_side(value)!=CGAL::ON_NEGATIVE_SIDE)
            throw std::invalid_argument("Native disjoint insertion forbids contacts and interior overlaps");
        set_.insert(value);
    }

    void complement() { set_.complement(); }
    void clear() { set_.clear(); }

    int relation(const PlanarPolygonSet& rhs) const
    {
        return static_cast<int>(set_.oriented_side(rhs.set_));
    }

    Eigen::VectorXi point_relation(const Matrix& rows) const
    {
        if (rows.cols()!=2 || !rows.allFinite()) throw std::invalid_argument("Expected finite (N,2) query coordinates");
        Eigen::VectorXi side(rows.rows());
        for (Eigen::Index i=0;i<rows.rows();++i)
            side(i)=static_cast<int>(set_.oriented_side(Point(rows(i,0),rows(i,1))));
        return side;
    }

    nb::object locate(const Matrix& rows) const
    {
        Region region;
        if (!set_.locate(query_point(rows),region)) return nb::none();
        return output_component(region);
    }

    nb::list components() const
    {
        std::list<Region> components;
        set_.polygons_with_holes(std::back_inserter(components));
        nb::list out;
        for (const auto& component:components) out.append(output_component(component));
        return out;
    }
};

Matrix connect(nb::iterable input)
{
    std::vector<Point> connected;
    CGAL::connect_holes(read_component(input),std::back_inserter(connected));
    Matrix output(connected.size(),2);
    RoundedVertices rounded;
    for (Eigen::Index i=0;i<output.rows();++i) {
        const auto [x,y]=rounded(connected[i]);
        output.row(i)<<x,y;
    }
    return output;
}
} // namespace

NB_MODULE(_planar_set_modes_2,m)
{
    nb::class_<PlanarPolygonSet>(m,"PlanarPolygonSet")
        .def(nb::init<nb::iterable,int>())
        .def("apply",&PlanarPolygonSet::apply)
        .def("insert_disjoint",&PlanarPolygonSet::insert_disjoint)
        .def("complement",&PlanarPolygonSet::complement)
        .def("clear",&PlanarPolygonSet::clear)
        .def("get_relation",&PlanarPolygonSet::relation)
        .def("get_point_relations",&PlanarPolygonSet::point_relation)
        .def("locate",&PlanarPolygonSet::locate)
        .def("get_components",&PlanarPolygonSet::components);
    m.def("connect_holes",&connect);
}
