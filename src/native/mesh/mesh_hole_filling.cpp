// CGAL 单个指定边界补孔与局部细化，保留原输入数组。
#include "mesh_hole_filling_contract.h"
#include <nanobind/stl/vector.h>
#include <CGAL/Polygon_mesh_processing/triangulate_hole.h>
#include <algorithm>
#include <cmath>
#include <iterator>
#include <numeric>
#include <CGAL/Intersections_3/Segment_3_Segment_3.h>
#include <CGAL/utility.h>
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
          bool refine,double density,bool prefer_planar,bool allow_cubic,double threshold_distance,
          bool use_delaunay,int fairing_continuity)
{
    if (fairing_continuity < -1 || fairing_continuity > 2 || (fairing_continuity >= 0 && !refine))
        throw std::invalid_argument("Fairing continuity must be 0, 1 or 2 and requires refinement");
    if (!std::isfinite(density) || density<1. || density>4.)
        throw std::invalid_argument("Refinement density must be in [1,4]");
    if (!std::isfinite(threshold_distance) || (threshold_distance<0. && threshold_distance!=-1.))
        throw std::invalid_argument("threshold_distance must be finite and non-negative");
    if (!prefer_planar && threshold_distance>=0.)
        throw std::invalid_argument("threshold_distance requires prefer_planar=True");
    if (!prefer_planar && !use_delaunay && !allow_cubic)
        throw std::invalid_argument("At least one hole triangulation search must be enabled");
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
    // 归一化包围盒对角线不超过 sqrt(3)；更大的阈值不会改变平面筛选结果。
    const double normalized_threshold=threshold_distance<0. ? -1. : (std::min)(threshold_distance/scale,2.);
    PMP::triangulate_hole(mesh,start,CGAL::parameters::face_output_iterator(std::back_inserter(faces_added))
        .use_2d_constrained_delaunay_triangulation(prefer_planar)
        .threshold_distance(normalized_threshold)
        .use_delaunay_triangulation(use_delaunay).do_not_use_cubic_algorithm(!allow_cubic));
    if (faces_added.empty())
        throw std::runtime_error("CGAL found no valid triangulation for the selected hole");
    if (refine) {
        const auto patch=faces_added;
        PMP::refine(mesh,patch,std::back_inserter(faces_added),std::back_inserter(vertices_added),
                    CGAL::parameters::density_control_factor(density));
    }

    // -1: not attempted (disabled or no new vertices), 0: solver failed, 1: solver succeeded.
    int fairing_status=-1;
    if (fairing_continuity>=0 && !vertices_added.empty()) {
        std::vector<Mesh::Point> pre_fair;
        pre_fair.reserve(vertices_added.size());
        for (auto v:vertices_added)
            pre_fair.push_back(mesh.point(v));
        const bool success=PMP::fair(mesh,vertices_added,
            CGAL::parameters::fairing_continuity(static_cast<unsigned int>(fairing_continuity)));
        fairing_status=success ? 1 : 0;
        if (!success)
            for (std::size_t i=0;i<vertices_added.size();++i)
                mesh.point(vertices_added[i])=pre_fair[i];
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
    return std::make_tuple(std::move(out_v),std::move(out_f),std::move(patch_f),std::move(patch_v),fairing_status);
}
Faces triangulate_polyline_impl(VRef vertices,bool prefer_planar,bool allow_cubic,
                                const VRef* guide)
{
    // 尾点可以复述起点，但不向算法或结果索引传入重复行。
    if (vertices.cols()!=3 || !vertices.allFinite())
        throw std::invalid_argument("Expected an ordered finite (N,3) boundary");
    Eigen::Index count=vertices.rows();
    if (count>=3 && (vertices.row(0).array()==vertices.row(count-1).array()).all())
        --count;
    if (count<3 || count>1024 || (allow_cubic && count>256))
        throw std::invalid_argument("Expected 3 to 1024 boundary vertices (at most 256 for cubic fallback)");
    const auto n=static_cast<int>(count);
    const auto original=vertices.topRows(n);
    std::vector<Point> points;
    points.reserve(n);
    std::set<Point> unique;
    for (int i=0;i<n;++i) {
        const Point p(original(i,0),original(i,1),original(i,2));
        if (!unique.insert(p).second)
            throw std::invalid_argument("Boundary points must be distinct except for a closing endpoint");
        points.push_back(p);
    }
    if (std::all_of(points.begin()+2,points.end(),[&](const Point& p){
            return CGAL::collinear(points[0],points[1],p); }))
        throw std::invalid_argument("Boundary points must not be collinear");

    using Segment=compas::Kernel::Segment_3;
    for (int i=0;i<n;++i) {
        const int j=(i+1)%n,k=(i+2)%n;
        const Segment edge(points[i],points[j]), next(points[j],points[k]);
        if (edge.has_on(points[k]) || next.has_on(points[i]))
            throw std::invalid_argument("Adjacent boundary segments overlap");
        for (int a=i+2;a<n;++a) {
            if (i==0 && a==n-1)
                continue;
            if (CGAL::do_intersect(edge,Segment(points[a],points[(a+1)%n])))
                throw std::invalid_argument("Boundary segments must not self-intersect");
        }
    }

    // 共享已有补孔的归一化策略；复检原坐标，返回索引不改原坐标。
    const Vec lo=original.colwise().minCoeff(),hi=original.colwise().maxCoeff(),
              span=hi-lo,center=lo+span/2;
    const double scale=span.maxCoeff();
    if (!span.allFinite() || !(scale>0.))
        throw std::invalid_argument("Boundary coordinates cannot be represented at a common scale");
    unique.clear();
    for (int i=0;i<n;++i) {
        const Vec p=(original.row(i).transpose()-center)/scale;
        const Point q(p.x(),p.y(),p.z());
        if (!unique.insert(q).second)
            throw std::invalid_argument("Boundary points collapse at a common scale");
        points[i]=q;
    }
    // CGAL 的索引构造器要求三元组接受三个 int。
    using Triangle=CGAL::Triple<int,int,int>;
    std::vector<Triangle> patch;
    patch.reserve(n-2);
    const auto np=CGAL::parameters::use_2d_constrained_delaunay_triangulation(prefer_planar)
        .use_delaunay_triangulation(true).do_not_use_cubic_algorithm(!allow_cubic);
    if (guide) {
        if (prefer_planar || guide->rows()!=n || guide->cols()!=3 || !guide->allFinite())
            throw std::invalid_argument("Expected one finite third point per cyclic edge with prefer_planar=False");
        std::vector<Point> third_points;
        third_points.reserve(n);
        for (int i=0;i<n;++i) {
            const int j=(i+1)%n;
            const Point a(original(i,0),original(i,1),original(i,2));
            const Point b(original(j,0),original(j,1),original(j,2));
            const Point p((*guide)(i,0),(*guide)(i,1),(*guide)(i,2));
            const Vec q=(guide->row(i).transpose()-center)/scale;
            if (!q.allFinite() || CGAL::collinear(a,b,p))
                throw std::invalid_argument("A third point produces a non-finite or degenerate incident face");
            const Point normalized(q.x(),q.y(),q.z());
            if (CGAL::collinear(points[i],points[j],normalized))
                throw std::invalid_argument("A guided incident face degenerates at a common scale");
            third_points.push_back(normalized);
        }
        PMP::triangulate_hole_polyline(points,third_points,std::back_inserter(patch),np);
    } else {
        PMP::triangulate_hole_polyline(points,std::back_inserter(patch),np);
    }
    if (patch.size()!=static_cast<std::size_t>(n-2))
        throw std::runtime_error("CGAL found no complete disk triangulation for the ordered boundary");

    Faces out(n-2,3);
    for (int i=0;i<n-2;++i)
        out.row(i)<<patch[i].first,patch[i].second,patch[i].third;
    try {
        const auto mesh=checked_input(original,out,true);
        const auto actual=loops(mesh);
        Loop forward(n);
        std::iota(forward.begin(),forward.end(),0);
        Loop reverse=forward;
        std::reverse(reverse.begin()+1,reverse.end());
        if (actual.size()!=1 || (actual[0].first!=forward && actual[0].first!=reverse))
            throw std::runtime_error("CGAL patch does not preserve the ordered boundary");
        // 边界半边与面绕序相反；输出面的沿边方向遵循输入环。
        if (actual[0].first==forward)
            out.col(1).swap(out.col(2));
    } catch (const std::invalid_argument& e) {
        throw std::runtime_error(std::string("CGAL polyline fill returned an invalid patch: ")+e.what());
    }
    return out;
}
Faces triangulate_polyline(VRef vertices,bool prefer_planar,bool allow_cubic)
{
    return triangulate_polyline_impl(vertices,prefer_planar,allow_cubic,nullptr);
}

Faces triangulate_polyline_guided(VRef vertices,VRef third_points,bool allow_cubic)
{
    return triangulate_polyline_impl(vertices,false,allow_cubic,&third_points);
}
}
}

NB_MODULE(_mesh_hole_filling,m)
{
    m.def("loops",&hole_filling::list_loops,nb::call_guard<nb::gil_scoped_release>());
    m.def("fill",&hole_filling::fill,nb::call_guard<nb::gil_scoped_release>());
    m.def("triangulate_polyline_guided",&hole_filling::triangulate_polyline_guided,
          nb::call_guard<nb::gil_scoped_release>());
    m.def("triangulate_polyline",&hole_filling::triangulate_polyline,nb::call_guard<nb::gil_scoped_release>());
}
