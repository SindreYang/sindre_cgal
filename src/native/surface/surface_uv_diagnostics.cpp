// 外部 UV 的原生一一性与原生 MVC 后处理，检查数值及实际求解状态。
#include "surface_uv_extra.h"
#include <CGAL/Surface_mesh_parameterization/LSCM_parameterizer_3.h>
#include <CGAL/Surface_mesh_parameterization/MVC_post_processor_3.h>
#include <limits>

namespace surface_uv {
bool native_injective(const Mesh& mesh,Halfedge border,const UVMap& uv)
{
    return SMP::LSCM_parameterizer_3<Mesh>{}.is_one_to_one_mapping(mesh,border,uv);
}

namespace {
UVMap load_uv(Mesh& mesh,VRef uv)
{
    if (std::size_t(uv.rows())!=mesh.number_of_vertices() || uv.cols()!=2 || !uv.allFinite())
        throw std::invalid_argument("Expected finite (N,2) UV rows matching the input vertices");
    auto property=empty_uv_map(mesh);
    for (auto v:mesh.vertices()) property[v]=Point2(uv(v.idx(),0),uv(v.idx(),1));
    return property;
}

bool injective(VRef v,FRef f,VRef uv)
{
    auto [mesh,border]=checked_disk(v,f);
    const auto property=load_uv(mesh,uv);
    if (exact_uv_orientation(f,uv)==CGAL::COLLINEAR || !simple_outline(mesh,border,uv)) return false;
    return native_injective(mesh,border,property);
}

void require_stable_uv_geometry(FRef f,const UVMap& uv)
{
    for (Eigen::Index i=0;i<f.rows();++i) {
        const auto a=uv[Vertex(f(i,0))], b=uv[Vertex(f(i,1))], c=uv[Vertex(f(i,2))];
        if (CGAL::orientation(a,b,c)==CGAL::COLLINEAR)
            throw std::invalid_argument("MVC postprocess does not accept degenerate UV triangles");
        for (const double q:{CGAL::squared_distance(a,b),CGAL::squared_distance(b,c),CGAL::squared_distance(c,a)})
            if (!(q>0.) || !std::isfinite(q))
                throw std::invalid_argument("MVC postprocess requires finite positive squared UV edge lengths");
        const double area=compas::Kernel::Triangle_2(a,b,c).area();
        if (!std::isnormal(area))
            throw std::invalid_argument("MVC postprocess requires representable signed UV areas");
    }
}

// CGAL 6.2.1 的 MVC 外层不传播求解器失败。保持其默认求解器，只在调用点
// 检查真实状态，从而不会把原 UV 误报为新的修复结果。
using Mvc_default_solver=SMP::MVC_post_processor_3<Mesh>::Solver_traits;
struct Checked_solver : Mvc_default_solver {
    unsigned* count;
    explicit Checked_solver(unsigned& solved):count(&solved) {}
    bool linear_solver(const Matrix& a,const Vector& b,Vector& x,NT& d) {
        if (!Mvc_default_solver::linear_solver(a,b,x,d) || !x.eigen_object().allFinite() || d!=1.)
            throw std::runtime_error("CGAL MVC linear system could not be solved");
        ++*count;
        return true;
    }
};

MatD postprocess(VRef v,FRef f,VRef uv)
{
    auto [mesh,border]=checked_disk(v,f);
    auto property=load_uv(mesh,uv);
    if (!simple_outline(mesh,border,uv))
        throw std::invalid_argument("MVC postprocess requires a simple UV boundary");
    require_stable_uv_geometry(f,property);
    auto ids=mesh.add_property_map<Vertex,int>("v:mvc_post_row",-1).first;
    for (auto node:mesh.vertices()) ids[node]=static_cast<int>(node.idx());
    unsigned solved=0;
    const auto status=SMP::MVC_post_processor_3<Mesh,Checked_solver>{Checked_solver(solved)}
                          .parameterize(mesh,border,property,ids);
    if (status!=SMP::OK || solved!=2)
        throw std::runtime_error("CGAL MVC postprocess did not complete both coordinate solves");
    auto result=read_uv(mesh,property);
    if (exact_uv_orientation(f,result)==CGAL::COLLINEAR || !simple_outline(mesh,border,result)
        || !native_injective(mesh,border,property))
        throw std::runtime_error("CGAL MVC postprocess did not produce an injective UV chart");
    return result;
}
}

void bind_uv_diagnostics(nb::module_& m)
{
    m.def("is_uv_injective",&injective,nb::call_guard<nb::gil_scoped_release>());
    m.def("postprocess_uv_mvc",&postprocess,nb::call_guard<nb::gil_scoped_release>());
}
}
