// 原生 CGAL Mesh_3：有界多材料标量场生成四面体及定向材料界面。
#include "compas.h"
#include <CGAL/Labeled_mesh_domain_3.h>
#include <CGAL/Mesh_complex_3_in_triangulation_3.h>
#include <CGAL/Mesh_criteria_3.h>
#include <CGAL/Mesh_triangulation_3.h>
#include <CGAL/make_mesh_3.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

namespace {
using K=compas::Kernel;
using P=K::Point_3;
using Domain=CGAL::Labeled_mesh_domain_3<K>;
using Tr=CGAL::Mesh_triangulation_3<Domain,CGAL::Default,CGAL::Sequential_tag>::type;
using Complex=CGAL::Mesh_complex_3_in_triangulation_3<Tr>;
using M=compas::RowMatrixXd;
using I=compas::RowMatrixXi;
using V3=Eigen::Vector3d;
using Grid_idx=std::array<int,3>;
using Segment_ids=std::pair<std::size_t,std::size_t>;

class Fields
{
    Eigen::Ref<const M> data_;
    Eigen::Ref<const Eigen::VectorXi> materials_;
    Grid_idx dims_;
    V3 extents_;
public:
    Fields(Eigen::Ref<const M> data,Eigen::Ref<const Eigen::VectorXi> materials,
           Grid_idx dimensions,V3 extents)
        : data_(data),materials_(materials),dims_(dimensions),extents_(extents) {}

    int operator()(const P& p) const
    {
        const V3 point(p.x(),p.y(),p.z());
        if (!point.allFinite() || (point.array()<=0.).any() || (point.array()>=extents_.array()).any())
            return 0;
        Grid_idx low,high;
        std::array<double,3> frac;
        for (int i=0;i<3;++i) {
            const double coordinate=(dims_[i]-1)*point(i)/extents_(i);
            low[i]=(std::min)(dims_[i]-2,static_cast<int>(std::floor(coordinate)));
            high[i]=low[i]+1;
            frac[i]=coordinate-low[i];
        }
        for (Eigen::Index q=0;q<materials_.rows();++q) {
            const auto at=[&](int i,int j,int k) {
                return data_(q*dims_[0]+i,static_cast<Eigen::Index>(j)*dims_[2]+k);
            };
            const auto row=[&](int i,int j) { return std::lerp(at(i,j,low[2]),at(i,j,high[2]),frac[2]); };
            const auto slab=[&](int i) { return std::lerp(row(i,low[1]),row(i,high[1]),frac[1]); };
            if (std::lerp(slab(low[0]),slab(high[0]),frac[0])<0.)
                return materials_(q);
        }
        return 0;
    }

    Grid_idx coordinates(std::size_t n) const {
        const int k=static_cast<int>(n%dims_[2]); n/=dims_[2];
        const int j=static_cast<int>(n%dims_[1]); n/=dims_[1];
        return {static_cast<int>(n),j,k};
    }
    std::size_t index(const Grid_idx& p) const {
        return (std::size_t(p[0])*dims_[1]+p[1])*dims_[2]+p[2];
    }
    P position(std::size_t n) const {
        const auto k=coordinates(n);
        return P(k[0]*extents_(0)/(dims_[0]-1),k[1]*extents_(1)/(dims_[1]-1),k[2]*extents_(2)/(dims_[2]-1));
    }
    std::vector<int> classify_grid() const {
        std::vector<int> labels(std::size_t(dims_[0])*dims_[1]*dims_[2],0);
        std::set<int> found;
        for (std::size_t n=0;n<labels.size();++n) {
            const auto p=coordinates(n);
            const bool edge=p[0]==0 || p[0]==dims_[0]-1 || p[1]==0 || p[1]==dims_[1]-1
                           || p[2]==0 || p[2]==dims_[2]-1;
            for (Eigen::Index q=0;q<materials_.rows();++q) {
                const double value=data_(q*dims_[0]+p[0],static_cast<Eigen::Index>(p[1])*dims_[2]+p[2]);
                if (edge && value<=0.)
                    throw std::invalid_argument("All fields must be strictly positive on the grid boundary");
                if (value<0. && labels[n]==0) labels[n]=materials_(q);
            }
            if (labels[n]>0) found.insert(labels[n]);
        }
        if (found.size()!=static_cast<std::size_t>(materials_.rows()))
            throw std::invalid_argument("Every material needs a negative sample not hidden by priority");
        return labels;
    }
};

using Initial=std::pair<P,Domain::Index>;

std::vector<Initial> initial_points(const Fields& field,const Grid_idx& dims,
                                    const std::vector<int>& labels,const Domain& domain,int max_vertices)
{
    std::vector<bool> seen(labels.size(),false);
    std::vector<Initial> out;
    const auto intersect=domain.construct_intersection_object();
    for (std::size_t start=0;start<labels.size();++start) {
        if (seen[start] || labels[start]==0) continue;
        const int material=labels[start];
        std::vector<std::size_t> queue{start};
        seen[start]=true;
        std::map<int,Segment_ids> by_label;
        std::array<Segment_ids,6> extreme{};
        std::array<bool,6> has{};
        for (std::size_t q=0;q<queue.size();++q) {
            const auto node=queue[q];
            const auto p=field.coordinates(node);
            for (int a=0;a<3;++a) for (int s : {-1,1}) {
                auto neighbor=p;
                neighbor[a]+=s;
                if (neighbor[a]<0 || neighbor[a]>=dims[a]) continue;
                const auto next=field.index(neighbor);
                if (labels[next]==material) {
                    if (!seen[next]) { seen[next]=true; queue.push_back(next); }
                    continue;
                }
                by_label.try_emplace(labels[next],node,next);
                const int i=2*a+int(s>0);
                if (!has[i] || s*(p[a]-field.coordinates(extreme[i].first)[a])>0) {
                    has[i]=true;
                    extreme[i]={node,next};
                }
            }
        }
        std::set<Segment_ids> witnesses;
        for (const auto& [label,pair]:by_label) witnesses.insert(pair);
        for (std::size_t i=0;i<6;++i) if (has[i]) witnesses.insert(extreme[i]);
        std::size_t found=0;
        for (const auto& [a,b]:witnesses) {
            auto [point,idx,dim]=intersect(K::Segment_3(field.position(a),field.position(b)));
            if (dim!=2) continue;
            out.emplace_back(point,idx);
            ++found;
        }
        if (!found) throw std::runtime_error("Cannot compute an interface seed for a sampled material component");
        if (out.size()>=static_cast<std::size_t>(max_vertices))
            throw std::runtime_error("Material interface seed vertices exceed the Mesh_3 budget");
    }
    return out;
}

auto generate(Eigen::Ref<const M> values, Eigen::Ref<const Eigen::VectorXi> labels,
              int nx,int ny,int nz,const V3& origin,const V3& spacing,
              double cell_size,double facet_size,double facet_distance,double angle,
              double radius_edge_ratio,int max_vertices,unsigned seed)
{
    if (nx<4 || ny<4 || nz<4 || labels.rows()==0 || !values.allFinite()
        || values.rows()!=labels.rows()*nx || values.cols()!=static_cast<Eigen::Index>(ny)*nz
        || !origin.allFinite() || !spacing.allFinite() || (spacing.array()<=0.).any())
        throw std::invalid_argument("Invalid finite grid, material labels, origin or positive spacing");
    std::set<int> label_set;
    for (const auto id:labels)
        if (id<=0 || !label_set.insert(id).second)
            throw std::invalid_argument("Material labels must be distinct positive int32 values");
    const V3 span=spacing.cwiseProduct(V3(nx-1,ny-1,nz-1));
    const V3 end=origin+span;
    const double norm=span.maxCoeff();
    if (!span.allFinite() || !end.allFinite() || ((origin+spacing).array()<=origin.array()).any()
        || ((end-spacing).array()>=end.array()).any())
        throw std::invalid_argument("Grid positions are not distinct representable coordinates");
    const V3 box=span/norm;
    const auto relative_length=[&](double size) {
        const double normalized=size/norm;
        return std::isfinite(normalized) && normalized>=1e-8 && normalized<=4.;
    };
    if (box.minCoeff()<1e-8 || !relative_length(cell_size) || !relative_length(facet_size)
        || !relative_length(facet_distance) || !std::isfinite(angle) || angle<=0. || angle>30.
        || !std::isfinite(radius_edge_ratio) || radius_edge_ratio<2. || max_vertices<8)
        throw std::invalid_argument("Invalid Mesh_3 criteria, axis aspect ratio or vertex budget");
    namespace params=CGAL::parameters;
    const Grid_idx dims{nx,ny,nz};
    const Fields field(values,labels,dims,box);
    const auto sampled_labels=field.classify_grid();
    CGAL::Random rng(seed);
    const Domain domain(field,K::Iso_cuboid_3(0.,0.,0.,box.x(),box.y(),box.z()),
        params::relative_error_bound((std::min)(1e-5,facet_distance/norm*.01)).p_rng(&rng));
    const auto seeds=initial_points(field,dims,sampled_labels,domain,max_vertices);
    const CGAL::Mesh_criteria_3<Tr> criteria(params::facet_angle(angle)
        .facet_size(facet_size/norm).facet_distance(facet_distance/norm)
        .cell_radius_edge_ratio(radius_edge_ratio).cell_size(cell_size/norm));
    CGAL::Mesh_error_code error=CGAL::CGAL_MESH_3_NO_ERROR;
    const auto options=params::mesh_3_options(params::maximal_number_of_vertices(std::size_t(max_vertices))
        .pointer_to_error_code(&error));
    const auto mesh=CGAL::make_mesh_3<Complex>(domain,criteria,
        params::no_perturb().no_exude().initial_points(std::cref(seeds)).mesh_options(options.v));
    if (error!=CGAL::CGAL_MESH_3_NO_ERROR)
        throw std::runtime_error("Labeled Mesh_3: "+CGAL::mesh_error_string(error));
    const auto& tr=mesh.triangulation();
    const auto nt=mesh.number_of_cells_in_complex(), nf=mesh.number_of_facets_in_complex();
    if (!nt || !nf || (std::max)(nt,nf)>static_cast<std::size_t>((std::numeric_limits<int>::max)())
        || tr.number_of_vertices()>static_cast<std::size_t>(max_vertices))
        throw std::runtime_error("Labeled Mesh_3 is empty or exceeds output budget");

    std::vector<P> positions;
    std::map<Tr::Vertex_handle,int> index;
    const auto id=[&](Tr::Vertex_handle p) {
        if (const auto it=index.find(p); it!=index.end()) return it->second;
        const auto q=p->point().point();
        const double x=std::fma(q.x(),norm,origin.x()),y=std::fma(q.y(),norm,origin.y()),
                     z=std::fma(q.z(),norm,origin.z());
        if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z)
            || q.x()<0. || q.x()>box.x() || q.y()<0. || q.y()>box.y() || q.z()<0. || q.z()>box.z())
            throw std::runtime_error("Labeled Mesh_3 vertex lies outside the bounded grid");
        const int i=static_cast<int>(positions.size());
        positions.emplace_back(x,y,z);
        index.emplace(p,i);
        return i;
    };
    I cells(nt,4), faces(nf,3), pairs(nf,2);
    Eigen::VectorXi materials(nt);
    std::set<int> recovered;
    const auto region=[&](Tr::Cell_handle c) {
        return tr.is_infinite(c)?0:mesh.subdomain_index(c);
    };
    std::size_t expected_facets=0;
    int r=0;
    for (Tr::Cell_handle c:mesh.cells_in_complex()) {
        const int label=region(c);
        if (!label_set.contains(label))
            throw std::runtime_error("Labeled Mesh_3 returned an unknown material");
        recovered.insert(label);
        materials(r)=label;
        for (int i=0;i<4;++i) cells(r,i)=id(c->vertex(i));
        const auto sign=CGAL::orientation(positions[cells(r,0)],positions[cells(r,1)],
                                         positions[cells(r,2)],positions[cells(r,3)]);
        if (sign==CGAL::COPLANAR)
            throw std::runtime_error("Labeled Mesh_3 tetrahedron collapses at float64 output scale");
        if (sign==CGAL::NEGATIVE) std::swap(cells(r,0),cells(r,1));
        for (int i=0;i<4;++i) {
            const int other=region(c->neighbor(i));
            if (other!=label && (other==0 || label<other)) {
                if (!mesh.is_in_complex(Tr::Facet(c,i)))
                    throw std::runtime_error("Labeled Mesh_3 omitted a material transition facet");
                ++expected_facets;
            }
        }
        ++r;
    }
    if (recovered!=label_set || expected_facets!=nf)
        throw std::runtime_error("Labeled Mesh_3 did not recover all materials or coherent interfaces");
    r=0;
    for (auto f:mesh.facets_in_complex()) {
        int a=region(f.first), b=region(f.first->neighbor(f.second));
        if (a==b || (a!=0&&!label_set.contains(a)) || (b!=0&&!label_set.contains(b)))
            throw std::runtime_error("Mesh_3 interface does not separate distinct materials");
        const auto patch=mesh.surface_patch_index(f);
        if (patch!=std::make_pair((std::min)(a,b),(std::max)(a,b)))
            throw std::runtime_error("Mesh_3 interface patch and adjacent material labels disagree");
        // 外界面朝向 0；内界面从较小材料标签朝向较大材料标签。
        if (a==0 || (b!=0 && a>b)) {
            std::swap(a,b);
            f=tr.mirror_facet(f);
        }
        std::array<int,3> corner;
        for (int j=0,k=0;j<4;++j) if (j!=f.second) corner[k++]=id(f.first->vertex(j));
        const int inside=id(f.first->vertex(f.second));
        const auto orient=CGAL::orientation(positions[corner[0]],positions[corner[1]],
                                            positions[corner[2]],positions[inside]);
        if (orient==CGAL::COPLANAR)
            throw std::runtime_error("Mesh_3 interface collapses at float64 output scale");
        if (orient==CGAL::POSITIVE) std::swap(corner[0],corner[1]);
        faces.row(r)<<corner[0],corner[1],corner[2];
        pairs.row(r++)<<a,b;
    }
    M vertices(positions.size(),3);
    for (std::size_t i=0;i<positions.size();++i) vertices.row(i)<<positions[i].x(),positions[i].y(),positions[i].z();
    return std::make_tuple(std::move(vertices),std::move(cells),std::move(materials),
                           std::move(faces),std::move(pairs));
}
}

NB_MODULE(_labeled_volume_meshing,m) { m.def("generate",&generate); }
