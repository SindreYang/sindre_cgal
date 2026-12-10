// CGAL 单个指定边界补孔与局部细化，保留原输入数组。
#include "mesh_hole_filling_contract.h"
#include <nanobind/stl/vector.h>
#include <CGAL/Polygon_mesh_processing/triangulate_hole.h>
#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <set>
#include <stdexcept>
#include <tuple>

namespace hole_filling {
namespace {
namespace PMP=CGAL::Polygon_mesh_processing;
using Point=compas::Point;
using Vec=Eigen::Vector3d;

std::vector<Loop> list_loops(VRef v,FRef f)
{
    const auto mesh=checked_input(v,f,false);
    std::vector<Loop> out;
    for (const auto& [loop,h]:loops(mesh))
        out.push_back(loop);
    return out;
}

Loop read_loop(Eigen::Ref<const Eigen::VectorXi> input,int n)
{
    Loop selected;
    if (input.size())
        selected.assign(input.data(),input.data()+input.size());
    if (selected.size()>1 && selected.back()==selected.front())
        selected.pop_back();
    if (selected.size()<3 || std::set<int>(selected.begin(),selected.end()).size()!=selected.size()
        || *std::min_element(selected.begin(),selected.end())<0
        || *std::max_element(selected.begin(),selected.end())>=n)
        throw std::invalid_argument("Expected a complete boundary loop with distinct original vertex indices");
    std::rotate(selected.begin(),std::min_element(selected.begin(),selected.end()),selected.end());
    return selected;
}

bool same_cycle(const Tri& triangle,FRef input,int i)
{
    for (int s=0;s<3;++s)
        if (triangle[0]==input(i,s) && triangle[1]==input(i,(s+1)%3)
            && triangle[2]==input(i,(s+2)%3))
            return true;
    return false;
}

auto fill(VRef vertices,FRef faces,Eigen::Ref<const Eigen::VectorXi> boundary,
          bool refine,double density,bool prefer_planar,bool allow_cubic)
{
    if (!std::isfinite(density) || density<1. || density>4.)
        throw std::invalid_argument("Refinement density must be in [1,4]");
    auto mesh=checked_input(vertices,faces,true);
    const int original_v=static_cast<int>(vertices.rows()), original_f=static_cast<int>(faces.rows());
    const Loop selected=read_loop(boundary,original_v);
    Loop reversed=selected;
    std::reverse(reversed.begin()+1,reversed.end());
    auto original_loops=loops(mesh);
    auto chosen=std::find_if(original_loops.begin(),original_loops.end(),[&](const auto& item){
        return item.first==selected || item.first==reversed;
    });
    if (chosen==original_loops.end())
        throw std::invalid_argument("Selected indices do not follow one complete boundary cycle");
    if (allow_cubic && selected.size()>256)
        throw std::invalid_argument("Cubic hole filling is limited to 256 boundary vertices");
    const auto start=chosen->second;
    original_loops.erase(chosen);

    // 在共同坐标尺度寻找补面，输出中原始顶点精确拷贝，不经过反归一化。
    const Vec lo=vertices.colwise().minCoeff(),hi=vertices.colwise().maxCoeff(),
              span=hi-lo,center=lo+span/2;
    const double scale=span.maxCoeff();
    if (!span.allFinite() || !(scale>0.))
        throw std::invalid_argument("Hole filling coordinates cannot be represented at a common scale");
    std::vector<Point> baseline;
    baseline.reserve(original_v);
    std::set<Point> unique;
    for (auto v:mesh.vertices()) {
        const Vec x=(vertices.row(v.idx()).transpose()-center)/scale;
        const Point p(x.x(),x.y(),x.z());
        if (!unique.insert(p).second)
            throw std::invalid_argument("Input locations are not distinct at the common scale");
        mesh.point(v)=p;
        baseline.push_back(p);
    }
    for (auto f:mesh.faces()) {
        const Tri t=face_rows(mesh,f);
        if (!(CGAL::cross_product(baseline[t[1]]-baseline[t[0]],baseline[t[2]]-baseline[t[0]])
                .squared_length()>(std::numeric_limits<double>::min)()))
            throw std::invalid_argument("A hole filling input triangle degenerates at the common scale");
    }
    std::vector<Mesh::Face_index> faces_added;
    std::vector<Mesh::Vertex_index> vertices_added;
    PMP::triangulate_hole(mesh,start,CGAL::parameters::face_output_iterator(std::back_inserter(faces_added))
        .use_2d_constrained_delaunay_triangulation(prefer_planar)
        .use_delaunay_triangulation(true).do_not_use_cubic_algorithm(!allow_cubic));
    if (faces_added.empty())
        throw std::runtime_error("CGAL found no valid triangulation for the selected hole");
    if (refine) {
        const auto patch=faces_added;
        PMP::refine(mesh,patch,std::back_inserter(faces_added),std::back_inserter(vertices_added),
                    CGAL::parameters::density_control_factor(density));
    }

    const auto max_int=static_cast<std::size_t>((std::numeric_limits<int>::max)());
    if (mesh.number_of_vertices()>max_int || mesh.number_of_faces()>max_int)
        throw std::overflow_error("Hole fill output exceeds int32 array index limits");
    if (mesh.number_of_vertices()<static_cast<std::size_t>(original_v)
        || mesh.number_of_faces()<=static_cast<std::size_t>(original_f))
        throw std::runtime_error("Hole fill did not append a patch without removing input geometry");

    const auto current_loops=loops(mesh);
    if (original_loops.size()!=current_loops.size())
        throw std::runtime_error("Hole fill changed the number of unintended boundary loops");
    for (std::size_t i=0;i<current_loops.size();++i)
        if (original_loops[i].first!=current_loops[i].first)
            throw std::runtime_error("Hole fill altered an unselected boundary loop");
    validate_patch(mesh,original_v,original_f,selected);

    Matrix out_v(mesh.number_of_vertices(),3);
    Faces out_f(mesh.number_of_faces(),3);
    out_v.topRows(original_v)=vertices;
    out_f.topRows(original_f)=faces;
    for (auto v:mesh.vertices()) {
        const auto i=v.idx();
        const auto& p=mesh.point(v);
        if (i>=mesh.number_of_vertices())
            throw std::runtime_error("CGAL returned noncontiguous mesh vertices");
        if (i<static_cast<std::size_t>(original_v)) {
            if (p!=baseline[i])
                throw std::runtime_error("Hole fill modified an original vertex");
        } else {
            const Vec q(p.x(),p.y(),p.z());
            out_v.row(i)=q*scale+center;
        }
    }
    for (auto f:mesh.faces()) {
        const auto i=f.idx();
        const Tri t=face_rows(mesh,f);
        if (i>=mesh.number_of_faces())
            throw std::runtime_error("CGAL returned noncontiguous mesh faces");
        if (i<static_cast<std::size_t>(original_f)) {
            if (!same_cycle(t,faces,static_cast<int>(i)))
                throw std::runtime_error("Hole fill modified an original face");
        } else {
            out_f.row(i)<<t[0],t[1],t[2];
        }
    }
    validate_output(out_v,out_f);

    Eigen::VectorXi patch_f(out_f.rows()-original_f),patch_v(out_v.rows()-original_v);
    for (Eigen::Index i=0;i<patch_f.size();++i) patch_f(i)=original_f+static_cast<int>(i);
    for (Eigen::Index i=0;i<patch_v.size();++i) patch_v(i)=original_v+static_cast<int>(i);
    return std::make_tuple(std::move(out_v),std::move(out_f),std::move(patch_f),std::move(patch_v));
}
}
}

NB_MODULE(_mesh_hole_filling,m)
{
    m.def("loops",&hole_filling::list_loops,nb::call_guard<nb::gil_scoped_release>());
    m.def("fill",&hole_filling::fill,nb::call_guard<nb::gil_scoped_release>());
}
