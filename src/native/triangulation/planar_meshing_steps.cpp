// 独立的原生逐步二维约束细化，保留批处理 API 的原默认。
#include "cdt_domain.h"
#include "planar_segments.h"
#include <nanobind/stl/optional.h>
#include <limits>
#include <memory>
#include <numbers>

namespace {
using Rows=cdt_domain::Rows;
using Matrix=compas::RowMatrixXd;
using Rings=std::vector<Matrix>;

template<class Tri,class Selected>
auto snapshot(const Tri& tr,Selected selected)
{
    constexpr int limit=(std::numeric_limits<int>::max)();
    if (tr.number_of_vertices()>limit || tr.number_of_faces()>limit)
        throw std::overflow_error("Too many planar CDT vertices or faces");
    Eigen::Index count=0;
    for (const auto f:tr.finite_face_handles()) if (selected(f)) ++count;
    Matrix vertices(tr.number_of_vertices(),3);
    compas::RowMatrixXi faces(count,3);
    std::map<typename Tri::Vertex_handle,int> ids;
    std::set<std::pair<double,double>> rounded;
    for (const auto v:tr.finite_vertex_handles()) {
        const int id=static_cast<int>(ids.size());
        const double x=CGAL::to_double(v->point().x()),y=CGAL::to_double(v->point().y());
        if (!std::isfinite(x) || !std::isfinite(y) || !rounded.emplace(x,y).second)
            throw std::overflow_error("Distinct CDT vertices must remain distinct finite float64 coordinates");
        ids.emplace(v,id);
        vertices.row(id)<<x,y,0;
    }
    Eigen::Index i=0;
    for (const auto f:tr.finite_face_handles()) {
        if (!selected(f)) continue;
        const int a=ids.at(f->vertex(0)), b=ids.at(f->vertex(1)), c=ids.at(f->vertex(2));
        cdt_domain::require_distinct_rounded_face(vertices,a,b,c);
        faces.row(i++)<<a,b,c;
    }
    return std::make_tuple(std::move(vertices),std::move(faces));
}

void steps_required(int count)
{
    if (count<=0) throw std::invalid_argument("Step count must be a positive int32");
}

class ConformingMesher2 {
    using K=planar::Kernel;
    using Vb=CGAL::Triangulation_vertex_base_2<K>;
    using Fb=CGAL::Constrained_triangulation_face_base_2<K,CGAL::Triangulation_face_base_with_info_2<int,K>>;
    using Tds=CGAL::Triangulation_data_structure_2<Vb,Fb>;
    using CDT=CGAL::Constrained_Delaunay_triangulation_2<K,Tds,CGAL::Exact_intersections_tag>;
    using Tri=CGAL::Constrained_triangulation_plus_2<CDT>;
    Tri tr_;
    bool gabriel_;
    std::vector<std::pair<Tri::Constraint_id,int>> rings_;
    CGAL::Triangulation_conformer_2<Tri> conformer_;

public:
    ConformingMesher2(Rows boundary,Rows points,const Rings& holes,const Rings& curves,bool gabriel)
        :gabriel_(gabriel),rings_(cdt_domain::insert_constraints(tr_,boundary,points,holes,curves)),
         conformer_(tr_)
    {
        if (gabriel_) conformer_.init_Gabriel();
        else conformer_.init_Delaunay();
    }

    bool done() { return conformer_.is_conforming_done(); }

    bool step(int count)
    {
        steps_required(count);
        for (int i=0;i<count && !done();++i) {
            if (gabriel_) conformer_.try_one_step_conforming_Gabriel();
            else conformer_.try_one_step_conforming_Delaunay();
        }
        return done();
    }

    auto get_criteria_status()
    {
        return std::make_tuple(conformer_.is_conforming_Delaunay(),conformer_.is_conforming_Gabriel());
    }

    auto get_mesh()
    {
        cdt_domain::mark_domain(tr_,rings_);
        return snapshot(tr_,[](const auto& f) { return f->info()==1; });
    }
};

class DelaunayRefiner2 {
    using K=compas::Kernel;
    using Vb=CGAL::Delaunay_mesh_vertex_base_2<K>;
    using Constraints=CGAL::Constrained_Delaunay_triangulation_face_base_2<K>;
    using FaceInfo=CGAL::Triangulation_face_base_with_info_2<int,K,Constraints>;
    using Fb=CGAL::Delaunay_mesh_face_base_2<K,FaceInfo>;
    using Tds=CGAL::Triangulation_data_structure_2<Vb,Fb>;
    using CDT=CGAL::Constrained_Delaunay_triangulation_2<K,Tds,CGAL::Exact_predicates_tag>;
    using Tri=CGAL::Constrained_triangulation_plus_2<CDT>;
    using Criteria=CGAL::Delaunay_mesh_size_criteria_2<Tri>;
    using Mesher=CGAL::Delaunay_mesher_2<Tri,Criteria>;
    Tri tr_;
    std::unique_ptr<Mesher> mesher_;

public:
    DelaunayRefiner2(Rows boundary,Rows points,const Rings& holes,const Rings& curves,
                     std::optional<double> min_angle,double max_length,Rows seeds,int seed_mode)
    {
        if (!std::isfinite(max_length) || max_length<0.)
            throw std::invalid_argument("maxlength must be finite and non-negative");
        double shape=max_length>0.?0.:0.125;
        if (min_angle) {
            const double angle=*min_angle;
            if (!std::isfinite(angle) || angle<0. || angle>20.7)
                throw std::invalid_argument("min_angle must be between 0 and 20.7 degrees");
            const double sine=std::sin(angle*std::numbers::pi_v<double>/180.0);
            shape=sine*sine;
        }
        const auto rings=cdt_domain::insert_constraints(tr_,boundary,points,holes,curves);
        const auto seed_points=cdt_domain::coordinates<Tri>(seeds);
        if (seed_mode<0 || seed_mode>2 || (seed_mode==0)!=seed_points.empty())
            throw std::invalid_argument("Use no seeds for ring mode, and at least one seed for include or exclude");
        mesher_=std::make_unique<Mesher>(tr_,Criteria(shape,max_length));
        if (seed_mode==0) {
            cdt_domain::mark_domain(tr_,rings);
            for (const auto f:tr_.all_face_handles()) f->set_in_domain(f->info()==1);
            mesher_->init(true);
        } else {
            for (const auto& p:seed_points) {
                Tri::Locate_type type;
                int local=-1;
                const auto face=tr_.locate(p,type,local);
                if (tr_.is_infinite(face) || (type!=Tri::FACE && type!=Tri::EDGE) ||
                    (type==Tri::EDGE && tr_.is_constrained(Tri::Edge(face,local))))
                    throw std::invalid_argument("Seeds must lie inside a finite region and off constrained boundaries and vertices");
            }
            mesher_->set_seeds(seed_points.begin(),seed_points.end(),seed_mode==1);
            mesher_->init(false);
        }
    }

    bool done() { return mesher_->is_refinement_done(); }

    bool step(int count)
    {
        steps_required(count);
        for (int i=0;i<count && !done();++i) mesher_->try_one_step_refine_mesh();
        return done();
    }

    auto get_mesh() const
    {
        return snapshot(tr_,[](const auto& f) { return f->is_in_domain(); });
    }
};
} // namespace

NB_MODULE(_planar_meshing_steps,m)
{
    nb::class_<ConformingMesher2>(m,"PlanarConformingMesher2")
        .def(nb::init<Rows,Rows,const Rings&,const Rings&,bool>())
        .def("is_done",&ConformingMesher2::done)
        .def("step",&ConformingMesher2::step)
        .def("get_criteria_status",&ConformingMesher2::get_criteria_status)
        .def("get_mesh",&ConformingMesher2::get_mesh);
    nb::class_<DelaunayRefiner2>(m,"PlanarDelaunayRefiner2")
        .def(nb::init<Rows,Rows,const Rings&,const Rings&,std::optional<double>,double,Rows,int>())
        .def("is_done",&DelaunayRefiner2::done)
        .def("step",&DelaunayRefiner2::step)
        .def("get_mesh",&DelaunayRefiner2::get_mesh);
}
