// 标准 EPECK Nef_3 有界集合和真实 CGAL Minkowski，独立于扩展核集合。
#include "bounded_nef_native.h"
#include <nanobind/stl/vector.h>
#include <cmath>

namespace {
using namespace bounded_nef_native;

class Bounded_nef {
    Nef nef_;

public:
    explicit Bounded_nef(const Nef& n):nef_(n) {}

    static Bounded_nef empty() {return Bounded_nef(Nef(Nef::EMPTY));}

    static Bounded_nef from_mesh(VRef v,FRef f,bool surface) {return Bounded_nef(bounded_nef_native::from_mesh(v,f,surface));}
    static Bounded_nef from_points(VRef v) {return Bounded_nef(bounded_nef_native::from_points(v));}
    static Bounded_nef from_segment(VRef v) {return Bounded_nef(bounded_nef_native::from_segment(v));}
    static Bounded_nef from_facet(VRef v) {return Bounded_nef(bounded_nef_native::from_facet(v));}

    bool is_empty() const { return nef_.is_empty(); }
    bool is_simple() const { return nef_.is_simple(); }
    bool is_valid() const { return valid_nef(nef_); }
    bool has_volume() const { return has_selected_volume(nef_); }
    bool compare(const Bounded_nef& other,int mode) const
    {
        switch (mode) {
        case 0: return nef_==other.nef_;
        case 1: return nef_<=other.nef_;
        case 2: return nef_<other.nef_;
        }
        throw std::invalid_argument("Unknown bounded Nef relation");
    }

    Bounded_nef set_operation(const Bounded_nef& other,int mode) const
    {
        switch (mode) {
        case 0: return Bounded_nef(nef_*other.nef_);
        case 1: return Bounded_nef(nef_+other.nef_);
        case 2: return Bounded_nef(nef_-other.nef_);
        case 3: return Bounded_nef(nef_^other.nef_);
        }
        throw std::invalid_argument("Unknown bounded Nef operation");
    }

    Bounded_nef transform(int mode) const
    {
        switch (mode) {
        case 0: return Bounded_nef(nef_.interior());
        case 1: return Bounded_nef(nef_.closure());
        case 2: return Bounded_nef(nef_.boundary());
        case 3: return Bounded_nef(nef_.regularization());
        }
        throw std::invalid_argument("Unknown bounded Nef topological operation");
    }

    Bounded_nef clip(double a,double b,double c,double d,int mode) const
    {
        if (!std::isfinite(a) || !std::isfinite(b) || !std::isfinite(c) || !std::isfinite(d) || (a==0. && b==0. && c==0.))
            throw std::invalid_argument("Nef clipping plane must be finite with a nonzero normal");
        if (mode<0 || mode>2) throw std::invalid_argument("Invalid Nef plane selection");
        if (nef_.is_empty()) return empty();
        const K::Plane_3 plane(-a,-b,-c,-d);
        const auto chosen=mode==0 ? Nef::CLOSED_HALFSPACE : mode==1 ? Nef::OPEN_HALFSPACE : Nef::PLANE_ONLY;
        Nef result=nef_.intersection(plane,chosen);
        if (!bounded(result) || !valid_nef(result)) throw std::runtime_error("CGAL bounded Nef plane intersection failed");
        return Bounded_nef(result);
    }

    std::tuple<Eigen::VectorXi,Eigen::VectorXi> locate(VRef v) const
    {
        nef_geometry::validate_points(v,0);
        Eigen::VectorXi marks(v.rows()),dim(v.rows());
        for (Eigen::Index i=0;i<v.rows();++i) {
            const auto h=nef_.locate(point(v(i,0),v(i,1),v(i,2)));
            Nef::Vertex_const_handle p;
            Nef::Halfedge_const_handle e;
            Nef::Halffacet_const_handle f;
            Nef::Volume_const_handle s;
            if (CGAL::assign(p,h)) {marks(i)=p->mark();dim(i)=0;}
            else if (CGAL::assign(e,h)) {marks(i)=e->mark();dim(i)=1;}
            else if (CGAL::assign(f,h)) {marks(i)=f->mark();dim(i)=2;}
            else if (CGAL::assign(s,h)) {marks(i)=s->mark();dim(i)=3;}
            else throw std::runtime_error("CGAL bounded Nef location returned no stratum");
        }
        return {std::move(marks),std::move(dim)};
    }

    Nef_mesh to_mesh(bool triangulate) const {return bounded_nef_native::to_mesh(nef_,triangulate);}

    Bounded_nef minkowski(const Bounded_nef& other) const {
        return Bounded_nef(bounded_nef_native::minkowski(nef_,other.nef_));
    }
};
}

void bind_bounded_nef_minkowski(nb::module_& m)
{
    nb::class_<Bounded_nef>(m,"BoundedNef")
        .def_static("empty",&Bounded_nef::empty)
        .def_static("from_mesh",&Bounded_nef::from_mesh)
        .def_static("from_points",&Bounded_nef::from_points)
        .def_static("from_segment",&Bounded_nef::from_segment)
        .def_static("from_facet",&Bounded_nef::from_facet)
        .def("is_empty",&Bounded_nef::is_empty)
        .def("is_simple",&Bounded_nef::is_simple)
        .def("is_valid",&Bounded_nef::is_valid)
        .def("has_volume",&Bounded_nef::has_volume)
        .def("compare",&Bounded_nef::compare)
        .def("set_operation",&Bounded_nef::set_operation)
        .def("transform",&Bounded_nef::transform)
        .def("clip",&Bounded_nef::clip)
        .def("locate",&Bounded_nef::locate)
        .def("to_mesh",&Bounded_nef::to_mesh)
        .def("minkowski",&Bounded_nef::minkowski);
}
