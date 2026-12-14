#include "cdt_domain.h"

#include <cmath>
#include <numbers>
#include <stdexcept>
#include <unordered_set>

#include <nanobind/stl/optional.h>

using vertex_base1 = CGAL::Triangulation_vertex_base_with_info_2<unsigned, compas::Kernel>;
using tds1 = CGAL::Triangulation_data_structure_2<vertex_base1>;
using dt = CGAL::Delaunay_triangulation_2<compas::Kernel, tds1>;

using vertex_base3 = CGAL::Delaunay_mesh_vertex_base_2<compas::Kernel>;
using face_constraint3 = CGAL::Constrained_Delaunay_triangulation_face_base_2<compas::Kernel>;
using face_info3 = CGAL::Triangulation_face_base_with_info_2<int, compas::Kernel, face_constraint3>;
using face_base3 = CGAL::Delaunay_mesh_face_base_2<compas::Kernel,face_info3>;
using tds3 = CGAL::Triangulation_data_structure_2<vertex_base3, face_base3>;
using itag = CGAL::Exact_predicates_tag;
using BaseCdt3 = CGAL::Constrained_Delaunay_triangulation_2<compas::Kernel, tds3, itag>;
using cdt3 = CGAL::Constrained_triangulation_plus_2<BaseCdt3>;
using criteria = CGAL::Delaunay_mesh_size_criteria_2<cdt3>;

compas::RowMatrixXi
pmp_delaunay_triangulation(Eigen::Ref<const compas::RowMatrixXd> vertices)
{
    dt triangulation;
    std::vector<std::pair<dt::Point, unsigned>> points(vertices.rows());

    for (int i = 0; i < vertices.rows(); i++)
    {
        dt::Point point = dt::Point(vertices(i, 0), vertices(i, 1));
        points[i] = std::make_pair(point, i);
    }

    triangulation.insert(points.begin(), points.end());

    compas::RowMatrixXi faces(triangulation.number_of_faces(), 3);

    int j = 0;
    for (dt::Finite_faces_iterator fit = triangulation.finite_faces_begin(); fit != triangulation.finite_faces_end(); fit++)
    {
        dt::Face_handle face = fit;

        faces(j, 0) = face->vertex(0)->info();
        faces(j, 1) = face->vertex(1)->info();
        faces(j, 2) = face->vertex(2)->info();

        j++;
    }

    return faces;
}

namespace {
void set_mesh_domain(cdt3& tr)
{
    for (auto f : tr.all_face_handles()) f->set_in_domain(f->info()==1);
}

std::vector<cdt3::Point> excluded_component_seeds(const cdt3& tr)
{
    using Face=cdt3::Face_handle;
    std::unordered_set<Face> visited;
    std::vector<cdt3::Point> seeds;
    for (Face start : tr.all_face_handles()) {
        if (start->is_in_domain() || !visited.insert(start).second) continue;
        std::deque<Face> pending{start};
        bool unbounded=false;
        std::optional<cdt3::Point> sample;
        while (!pending.empty()) {
            Face f=pending.front();
            pending.pop_front();
            if (tr.is_infinite(f)) unbounded=true;
            if (!sample && !unbounded) {
                const auto& a=f->vertex(0)->point();
                const auto& b=f->vertex(1)->point();
                const auto& c=f->vertex(2)->point();
                const auto centroid=CGAL::centroid(a,b,c);
                int i;
                cdt3::Locate_type type;
                if (tr.locate(centroid,type,i,f)==f && type==cdt3::FACE)
                    sample=centroid;
            }
            for (int i=0; i<3; ++i) {
                Face n=f->neighbor(i);
                if (!tr.is_constrained(cdt3::Edge(f,i)) && visited.insert(n).second) {
                    if (n->is_in_domain())
                        throw std::runtime_error("Lloyd exclusion crossed an open domain boundary");
                    pending.push_back(n);
                }
            }
        }
        // 无界分量由 CGAL 自动排除，其他分量必须有真实的内部采样点。
        if (!unbounded) {
            if (!sample)
                throw std::runtime_error("No representable interior seed for an excluded Lloyd component");
            seeds.push_back(*sample);
        }
    }
    return seeds;
}
}

std::tuple<compas::RowMatrixXd, compas::RowMatrixXi>
pmp_refined_delaunay_mesh(
    Eigen::Ref<const compas::RowMatrixXd> boundary_vertices,
    Eigen::Ref<const compas::RowMatrixXd> internal_vertices,
    const std::vector<compas::RowMatrixXd> & holes,
    const std::vector<compas::RowMatrixXd> & curves,
    std::optional<double> min_angle,
    double max_length,
    bool is_optimized)
{
    if (!std::isfinite(max_length) || max_length < 0.0) {
        throw std::invalid_argument("maxlength must be finite and non-negative");
    }
    if (min_angle && (!std::isfinite(*min_angle) || *min_angle < 0.0 || *min_angle > 20.7)) {
        throw std::invalid_argument("min_angle must be between 0 and 20.7 degrees");
    }
    double shape_bound = max_length > 0.0 ? 0.0 : 0.125;
    if (min_angle) {
        // CGAL 的形状条件使用最小角正弦的平方，而非角度值。
        const double sine = std::sin(*min_angle * std::numbers::pi_v<double> / 180.0);
        shape_bound = sine * sine;
    }
    cdt3 triangulation;

    const auto rings=cdt_domain::insert_constraints(
        triangulation,boundary_vertices,internal_vertices,holes,curves);
    cdt_domain::mark_domain(triangulation,rings);
    set_mesh_domain(triangulation);

    const criteria mesh_criteria(shape_bound, max_length);
    CGAL::refine_Delaunay_mesh_2(
        triangulation,CGAL::parameters::criteria(mesh_criteria).domain_is_initialized(true));

    cdt_domain::mark_domain(triangulation,rings);
    set_mesh_domain(triangulation);
    if (is_optimized)
    {
        // 一个孔可被普通约束切成多个分量。为每个排除分量选真实内部点，
        // 不用凹环顶点均值；Lloyd 完成后再按环角色核对/重标记。
        const auto seeds=excluded_component_seeds(triangulation);
        CGAL::lloyd_optimize_mesh_2(triangulation,
                                  CGAL::parameters::max_iteration_number(100).seeds(seeds));
        cdt_domain::mark_domain(triangulation,rings);
        set_mesh_domain(triangulation);
    }

    // Count faces in domain
    int face_count = 0;
    for (cdt3::Finite_faces_iterator fit = triangulation.finite_faces_begin(); fit != triangulation.finite_faces_end(); fit++)
    {
        if (fit->is_in_domain())
        {
            face_count++;
        }
    }

    if (face_count==0)
        throw std::invalid_argument("No triangles remain in the refined bounded domain");

    // Prepare result matrices
    compas::RowMatrixXd vertices_out(triangulation.number_of_vertices(), 3);
    compas::RowMatrixXi faces_out(face_count, 3);

    // Make vertex index map
    std::unordered_map<cdt3::Vertex_handle, unsigned> vertex_indices;

    // Load vertices
    int i = 0;
    for (cdt3::Vertex_handle vertex : triangulation.finite_vertex_handles())
    {
        cdt3::Point point = vertex->point();
        vertex_indices.insert({vertex, i});

        vertices_out(i, 0) = point.hx();
        vertices_out(i, 1) = point.hy();
        vertices_out(i, 2) = 0.0;

        i++;
    }

    // Load faces
    int j = 0;
    for (cdt3::Finite_faces_iterator fit = triangulation.finite_faces_begin(); fit != triangulation.finite_faces_end(); fit++)
    {
        if (fit->is_in_domain())
        {
            cdt3::Face_handle face = fit;
            cdt3::Vertex_handle v0 = face->vertex(0);
            cdt3::Vertex_handle v1 = face->vertex(1);
            cdt3::Vertex_handle v2 = face->vertex(2);

            const int a=vertex_indices.at(v0), b=vertex_indices.at(v1), c=vertex_indices.at(v2);
            cdt_domain::require_distinct_rounded_face(vertices_out,a,b,c);
            faces_out.row(j) << a,b,c;

            j++;
        }
    }

    return std::make_tuple(vertices_out, faces_out);
}

NB_MODULE(_triangulation, m) {

    
    m.def(
        "delaunay_triangulation",
        &pmp_delaunay_triangulation,
        "Create a Delaunay triangulation from a set of points.",
        "vertices"_a);

    m.def(
        "constrained_delaunay_triangulation",
        &pmp_constrained_delaunay_triangulation,
        "Create a constrained Delaunay triangulation with boundary, holes, and constraints.",
        "boundary_vertices"_a,
        "internal_vertices"_a,
        "holes"_a,
        "curves"_a,
        "is_conforming"_a = false,
        nb::kw_only(),
        "is_gabriel"_a = false);

    m.def(
        "refined_delaunay_mesh",
        &pmp_refined_delaunay_mesh,
        "Create a refined Delaunay mesh with quality constraints.",
        "boundary_vertices"_a,
        "internal_vertices"_a,
        "holes"_a,
        "curves"_a,
        "min_angle"_a.none() = nb::none(),
        "max_length"_a = 0.0,
        "is_optimized"_a = true);
}