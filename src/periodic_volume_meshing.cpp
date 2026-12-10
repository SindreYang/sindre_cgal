// 原生 Periodic_3_mesh_3：单位周期立方体中，按标量场生成带材料编号的体网格。
#include <CGAL/Periodic_3_mesh_3/config.h>
#include "compas.h"
#include <CGAL/Labeled_mesh_domain_3.h>
#include <CGAL/Mesh_complex_3_in_triangulation_3.h>
#include <CGAL/Mesh_criteria_3.h>
#include <CGAL/Periodic_3_mesh_triangulation_3.h>
#include <CGAL/make_periodic_3_mesh_3.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>
#include <tuple>

namespace {
using K = compas::Kernel;
using Domain = CGAL::Labeled_mesh_domain_3<K>;
using Tr = CGAL::Periodic_3_mesh_triangulation_3<Domain>::type;
using Complex = CGAL::Mesh_complex_3_in_triangulation_3<Tr>;
using Rows = Eigen::Ref<const compas::RowMatrixXd>;
using I = compas::RowMatrixXi;
using P = K::Point_3;

class Field
{
    Rows data_;
    std::array<int,3> n_;
    double level_;
    int upper_material_;

public:
    Field(Rows data, int ny, int nz, double level, bool both) :
        data_(data), n_{static_cast<int>(data.rows()),ny,nz}, level_(level),
        upper_material_(both?2:0)
    {}

    int operator()(const P& p) const
    {
        const std::array<double,3> point{p.x(),p.y(),p.z()};
        std::array<int,3> lo{}, hi{};
        std::array<double,3> t{};
        for (int d=0;d<3;++d) {
            const double u=point[d]-std::floor(point[d]);
            const double pos=u*n_[d];
            const int cell=static_cast<int>(std::floor(pos));
            lo[d]=cell<n_[d]?cell:0;
            hi[d]=(lo[d]+1)%n_[d];
            t[d]=pos-cell;
        }
        const auto at = [&](int a,int b,int c) {
            return data_(a,static_cast<Eigen::Index>(b)*n_[2]+c);
        };
        const auto row = [&](int a,int b) { return std::lerp(at(a,b,lo[2]),at(a,b,hi[2]),t[2]); };
        const auto slab = [&](int a) { return std::lerp(row(a,lo[1]),row(a,hi[1]),t[1]); };
        const double value = std::lerp(slab(lo[0]),slab(hi[0]),t[0]);
        return value<level_?1:upper_material_;
    }
};

auto generate(Rows grid, int ny, int nz, double level, bool both, double cell_size,
              double facet_size, double facet_distance, double facet_angle, double radius_edge_ratio,
              int max_vertices, unsigned seed)
{
    const auto limit=(std::numeric_limits<int>::max)();
    if (grid.rows()<4 || grid.rows()>limit || ny<4 || nz<4 || !grid.allFinite()
        || grid.cols()!=static_cast<Eigen::Index>(ny)*nz || !std::isfinite(level)
        || !(grid.minCoeff()<level && level<grid.maxCoeff()))
        throw std::invalid_argument("Expected a finite periodic grid with at least four samples per axis and a level strictly within its range");
    const auto size = [](double x) { return std::isfinite(x) && x>=1e-8 && x<=1.; };
    if (!size(cell_size) || !size(facet_size) || !size(facet_distance)
        || !std::isfinite(facet_angle) || facet_angle<=0. || facet_angle>30.
        || !std::isfinite(radius_edge_ratio) || radius_edge_ratio<2. || max_vertices<64)
        throw std::invalid_argument("Invalid periodic Mesh_3 criteria or vertex budget");
    namespace params=CGAL::parameters;
    CGAL::Random rng(seed);
    const Field label_function(grid,ny,nz,level,both);
    const Domain domain(label_function,K::Iso_cuboid_3(0.,0.,0.,1.,1.,1.),
                        params::relative_error_bound((std::min)(1e-5,facet_distance*.01)).p_rng(&rng));
    const CGAL::Mesh_criteria_3<Tr> criteria(params::facet_angle(facet_angle).facet_size(facet_size)
                        .facet_distance(facet_distance).cell_radius_edge_ratio(radius_edge_ratio).cell_size(cell_size));
    CGAL::Mesh_error_code error=CGAL::CGAL_MESH_3_NO_ERROR;
    const auto options=params::mesh_3_options(params::maximal_number_of_vertices(std::size_t(max_vertices))
                            .pointer_to_error_code(&error));
    const auto mesh=CGAL::make_periodic_3_mesh_3<Complex>(domain,criteria,
                        params::no_perturb().no_exude().mesh_options(options.v));
    if (error!=CGAL::CGAL_MESH_3_NO_ERROR)
        throw std::runtime_error("Periodic Mesh_3: "+CGAL::mesh_error_string(error));
    const auto& tr=mesh.triangulation();
    const auto nv=tr.number_of_vertices(), nt=mesh.number_of_cells_in_complex(), nf=mesh.number_of_facets_in_complex();
    if (!tr.is_1_cover() || nv==0 || nt==0 || nf==0)
        throw std::runtime_error("Periodic Mesh_3 returned no valid one-cover volume/surface");
    if ((std::max)({nv,nt,nf})>static_cast<std::size_t>(limit) || nv>static_cast<std::size_t>(max_vertices))
        throw std::runtime_error("Periodic Mesh_3 exceeded the vertex budget or int32 output capacity");
    std::map<Tr::Vertex_handle,int> ids;
    compas::RowMatrixXd v(nv,3);
    I t(nt,4), t_off(nt,12), f(nf,3), f_off(nf,9), patches(nf,2);
    Eigen::VectorXi materials(nt);
    int row=0;
    for (Tr::Vertex_handle a : tr.finite_vertex_handles()) {
        const auto p=a->point().point();
        v.row(row) << p.x(),p.y(),p.z();
        if (!v.row(row).allFinite() || (v.row(row).array()<0.).any() || (v.row(row).array()>=1.).any())
            throw std::runtime_error("Periodic Mesh_3 produced vertices outside the half-open canonical cube");
        ids.emplace(a,row++);
    }
    const auto fill = [&](Tr::Cell_handle cell, const auto& corners, I& indices, I& offsets, int r) {
        for (std::size_t k=0;k<corners.size();++k) {
            const int j=corners[k];
            auto off=tr.get_offset(cell,j);
            indices(r,k)=ids.at(cell->vertex(j));
            offsets(r,3*k)=off.x(); offsets(r,3*k+1)=off.y(); offsets(r,3*k+2)=off.z();
        }
    };
    const auto location = [&](Tr::Cell_handle c,int j) {
        const auto p=c->vertex(j)->point().point();
        const auto o=tr.get_offset(c,j);
        return P(p.x()+o.x(),p.y()+o.y(),p.z()+o.z());
    };

    row=0;
    std::array<std::size_t,3> counts{};
    for (Tr::Cell_handle c : mesh.cells_in_complex()) {
        const int material=mesh.subdomain_index(c);
        if (material!=1 && !(both && material==2))
            throw std::runtime_error("Periodic Mesh_3 produced an invalid material label");
        const auto side=CGAL::orientation(location(c,0),location(c,1),location(c,2),location(c,3));
        if (side==CGAL::COPLANAR)
            throw std::runtime_error("Periodic tetrahedron is degenerate after applying offsets");
        std::array<int,4> corner{0,1,2,3};
        if (side==CGAL::NEGATIVE) std::swap(corner[0],corner[1]);
        fill(c,corner,t,t_off,row);
        materials(row++)=material;
        ++counts[material];
    }
    if (!counts[1] || (both && !counts[2]))
        throw std::runtime_error("Periodic Mesh_3 did not recover each requested material region");

    row=0;
    for (auto facet : mesh.facets_in_complex()) {
        const auto pair=mesh.surface_patch_index(facet);
        if (mesh.subdomain_index(facet.first)!=1) facet=tr.mirror_facet(facet);
        const int other=both?2:0;
        if (pair!=std::make_pair((std::min)(1,other),(std::max)(1,other))
            || mesh.subdomain_index(facet.first)!=1
            || mesh.subdomain_index(facet.first->neighbor(facet.second))!=other)
            throw std::runtime_error("Periodic interface does not separate the expected material regions");
        std::array<int,3> corner{};
        for (int j=0,k=0;j<4;++j) if (j!=facet.second) corner[k++]=j;
        const auto c=facet.first;
        const auto side=CGAL::orientation(location(c,corner[0]),location(c,corner[1]),
                                         location(c,corner[2]),location(c,facet.second));
        if (side==CGAL::COPLANAR)
            throw std::runtime_error("Periodic interface facet collapses after applying offsets");
        if (side==CGAL::POSITIVE) std::swap(corner[0],corner[1]);
        fill(c,corner,f,f_off,row);
        patches.row(row++) << 1,other;
    }
    return std::make_tuple(std::move(v),std::move(t),std::move(t_off),std::move(materials),
                           std::move(f),std::move(f_off),std::move(patches));
}
}

NB_MODULE(_periodic_volume_meshing,m) { m.def("generate",&generate); }
