// CGAL 原生迭代等面积固定圆边界求解器，仅在一次性进程内运行。
#include "surface_uv_contract.h"
#include "surface_uv_isolated.h"
#include <CGAL/Surface_mesh_parameterization/Iterative_authalic_parameterizer_3.h>
#include <cmath>
#include <tuple>

namespace surface_uv {
namespace {
std::tuple<MatD, unsigned, double> iterative_authalic(VRef v,FRef f,unsigned max_iterations)
{
    if (max_iterations<1 || max_iterations>256)
        throw std::invalid_argument("authalic_iterations must be between 1 and 256");
    if (v.rows()>250'000 || f.rows()>500'000)
        throw std::invalid_argument("Iterative authalic mesh exceeds the worker input limit");
    auto [mesh,border]=checked_disk(v,f);

    // 保持统一等比尺度，不改变原始面顶点顺序或相对面积。
    const Eigen::Vector3d min=v.colwise().minCoeff().transpose();
    const Eigen::Vector3d span=v.colwise().maxCoeff().transpose()-min;
    const double extent=span.maxCoeff();
    if (!span.allFinite() || !(extent>0.))
        throw std::invalid_argument("Iterative authalic input extent is not representable");
    auto ids=mesh.add_property_map<Vertex,int>("v:iterative_authalic_index",-1).first;
    for (auto vertex:mesh.vertices()) {
        const auto row=vertex.idx();
        const Eigen::Vector3d p=(v.row(row).transpose()-min)/extent;
        mesh.point(vertex)=compas::Point(p.x(),p.y(),p.z());
        ids[vertex]=static_cast<int>(row);
    }
    for (auto face:mesh.faces()) {
        const auto h=mesh.halfedge(face);
        if (!(CGAL::squared_area(mesh.point(mesh.source(h)),mesh.point(mesh.target(h)),
                                 mesh.point(mesh.target(mesh.next(h))))>1e-24))
            throw std::invalid_argument("Iterative authalic requires nondegenerate triangles at a common scale");
    }

    auto uv=empty_uv_map(mesh);
    auto pins=mesh.add_property_map<Vertex,bool>("v:iterative_authalic_pin",false).first;
    unsigned best=max_iterations; // 原生覆盖它，返回最佳轮次，不是实际迭代总数。
    double error=std::numeric_limits<double>::quiet_NaN();
    const auto status=SMP::Iterative_authalic_parameterizer_3<Mesh>()
                        .parameterize(mesh,border,uv,ids,pins,best,error);
    if (status!=SMP::OK)
        throw std::runtime_error(std::string("CGAL iterative authalic failed: ")+SMP::get_error_message(status));
    if (best>=max_iterations || !std::isfinite(error) || error<0. || error>2.+1e-8)
        throw std::runtime_error("CGAL iterative authalic returned invalid best-round diagnostics");
    auto result=read_uv(mesh,uv);
    const auto orientation=exact_uv_orientation(f,result);
    if (orientation==CGAL::COLLINEAR || !simple_outline(mesh,border,result))
        throw std::runtime_error("CGAL iterative authalic returned a folded, degenerate or nonsimple UV chart");
    if (orientation==CGAL::CLOCKWISE) result.col(1)*=-1.;
    return {std::move(result),best,error};
}
}

void bind_uv_iterative_authalic(nb::module_& m)
{
    m.def("_parameterize_iterative_authalic",[](VRef v,FRef f,unsigned max_iterations) {
        require_single_task_worker();
        nb::gil_scoped_release unlocked;
        return iterative_authalic(v,f,max_iterations);
    });
}
}
