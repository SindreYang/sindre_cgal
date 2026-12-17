// CGAL Nef_3：有界或无界空间集合，保留开闭边界与低维分划标记。
#include "spatial_nef_native.h"
#include <nanobind/stl/pair.h>
#include <nanobind/stl/vector.h>

namespace {
using namespace spatial_nef_native;

class SphereLink {
    // CGAL 返回的局部 SNC_sphere_map 共享原顶点的分划句柄，不是深拷贝。
    // Nef 的只读引用计数副本须比 link_ 更长寿，否则临时输入销毁后查询悬空。
    const Nef owner_;
    Link link_;
public:
    SphereLink(const Nef& owner,Nef::Vertex_const_handle vertex)
        :owner_(owner),link_(owner_.get_sphere_map(vertex)) {}
    std::pair<Eigen::VectorXi,Eigen::VectorXi> locate(VRef rays) const
    {
        if (rays.cols()!=3 || !rays.allFinite()) throw std::invalid_argument("Expected finite spherical directions (N,3)");
        Eigen::VectorXi marks(rays.rows()),dim(rays.rows());
        for (Eigen::Index i=0;i<rays.rows();++i) {
            const auto [q,den]=homogeneous(std::array{rays(i,0),rays(i,1),rays(i,2)});
            if (q[0]==0 && q[1]==0 && q[2]==0) throw std::invalid_argument("Spherical direction must be nonzero");
            const auto item=link_.locate(Link::Sphere_point(q[0],q[1],q[2]));
            Link::SVertex_const_handle v;
            Link::SHalfedge_const_handle e;
            Link::SHalfloop_const_handle l;
            Link::SFace_const_handle f;
            if (CGAL::assign(v,item)) {marks(i)=v->mark(); dim(i)=0;}
            else if (CGAL::assign(e,item)) {marks(i)=e->mark(); dim(i)=1;}
            else if (CGAL::assign(l,item)) {marks(i)=l->mark(); dim(i)=1;}
            else if (CGAL::assign(f,item)) {marks(i)=f->mark(); dim(i)=2;}
            else throw std::runtime_error("CGAL vertex sphere direction had no marked stratum");
        }
        return {std::move(marks),std::move(dim)};
    }
};

class Spatial_nef
{
    Nef nef_;

public:
    explicit Spatial_nef(const Nef& nef) : nef_(nef) {}

    static Spatial_nef space(bool complete) {
        return Spatial_nef(Nef(complete?Nef::COMPLETE:Nef::EMPTY));
    }

    static Spatial_nef halfspace(double a,double b,double c,double d,bool closed)
    {
        if (a==0. && b==0. && c==0.)
            throw std::invalid_argument("A Nef halfspace needs a nonzero plane normal");
        const auto [q,den]=homogeneous(std::array{-a,-b,-c,-d});
        // CGAL 构造负侧；这里返回与二维 Nef 接口一致的正侧。
        return Spatial_nef(Nef(Kernel::Plane_3(q[0],q[1],q[2],q[3]),closed?Nef::INCLUDED:Nef::EXCLUDED));
    }

    static Spatial_nef from_mesh(VRef v,FRef f,bool open_surface) {return Spatial_nef(spatial_nef_native::from_mesh(v,f,open_surface));}
    static Spatial_nef from_polygon(VRef v) {return Spatial_nef(spatial_nef_native::from_polygon(v));}
    static Spatial_nef from_points(VRef v) {return Spatial_nef(spatial_nef_native::from_points(v));}
    static Spatial_nef from_segment(VRef v) {return Spatial_nef(spatial_nef_native::from_segment(v));}
    static Spatial_nef from_polylines(VRef v,const Eigen::VectorXi& offsets) {return Spatial_nef(spatial_nef_native::from_polylines(v,offsets));}

    bool empty() const { return nef_.is_empty(); }
    bool complete() const { return nef_.is_space(); }
    bool simple() const { return nef_.is_simple(); }
    bool valid() const { return valid_nef(nef_); }
    bool equal(const Spatial_nef& other) const { return nef_==other.nef_; }
    bool subset(const Spatial_nef& other) const { return nef_<=other.nef_; }
    bool proper_subset(const Spatial_nef& other) const { return nef_<other.nef_; }

    Spatial_nef clip(double a,double b,double c,double d,int mode) const
    {
        if (mode<0 || mode>2) throw std::invalid_argument("Invalid Nef plane selection");
        // 已有扩展核使用非 indexed SNC，CGAL 的直接裁剪模板要求 indexed；
        // 原生半空间布尔仍给出相同的精确集合。直接原生裁剪在标准核入口公开。
        const auto pos=halfspace(a,b,c,d,mode!=1);
        if (mode<2) return Spatial_nef(nef_*pos.nef_);
        const auto neg=halfspace(-a,-b,-c,-d,true);
        return Spatial_nef((nef_*pos.nef_)*neg.nef_);
    }

    Spatial_nef affine(VRef m) const
    {
        if (m.rows()!=3 || m.cols()!=4 || !m.allFinite())
            throw std::invalid_argument("Nef affine matrix must have finite shape (3,4)");
        std::array<double,12> raw;
        for (int i=0;i<3;++i) for (int j=0;j<4;++j) raw[4*i+j]=m(i,j);
        const auto [x,w]=homogeneous(raw);
        const Z det=x[0]*(x[5]*x[10]-x[6]*x[9])-x[1]*(x[4]*x[10]-x[6]*x[8])+x[2]*(x[4]*x[9]-x[5]*x[8]);
        if (det==0) throw std::invalid_argument("Nef affine transform must be exactly nonsingular");
        const Kernel::Aff_transformation_3 t(x[0],x[1],x[2],x[3],x[4],x[5],x[6],x[7],x[8],x[9],x[10],x[11],w);
        Nef n(nef_);
        n.transform(t);
        if (!valid_nef(n)) throw std::runtime_error("CGAL returned invalid transformed Nef storage");
        return Spatial_nef(n);
    }

    SphereLink sphere_map(double x,double y,double z) const
    {
        const auto q=point(x,y,z);
        const auto object=nef_.locate(q);
        Nef::Vertex_const_handle v;
        if (!CGAL::assign(v,object) || !Nef::Infi_box::is_standard(v->point()) || v->point()!=q)
            throw std::invalid_argument("Nef sphere map requires an exact finite vertex position");
        return SphereLink(nef_,v);
    }

    nef_geometry::Nef_mesh to_mesh(bool triangulate,bool general) const {
        return spatial_nef_native::to_mesh(nef_,triangulate,general);
    }

    auto locate(Eigen::Ref<const Matrix> points) const
    {
        if (points.cols()!=3 || !points.allFinite())
            throw std::invalid_argument("Expected finite (N,3) Nef query points");
        Eigen::VectorXi marks(points.rows()), dimension(points.rows());
        for (Eigen::Index i=0;i<points.rows();++i) {
            const auto [q,den]=homogeneous(std::array{points(i,0),points(i,1),points(i,2)});
            const auto obj=nef_.locate(Kernel::Point_3(q[0],q[1],q[2],den));
            Nef::Vertex_const_handle v;
            Nef::Halfedge_const_handle e;
            Nef::Halffacet_const_handle f;
            Nef::Volume_const_handle volume;
            // 固定版 Nef_3 的 contains(Object_handle) 未实现，读取原生 SNC 标记。
            if (CGAL::assign(v,obj)) { marks(i)=v->mark(); dimension(i)=0; }
            else if (CGAL::assign(e,obj)) { marks(i)=e->mark(); dimension(i)=1; }
            else if (CGAL::assign(f,obj)) { marks(i)=f->mark(); dimension(i)=2; }
            else if (CGAL::assign(volume,obj)) { marks(i)=volume->mark(); dimension(i)=3; }
            else throw std::runtime_error("CGAL Nef point location returned no stratum");
        }
        return std::make_pair(std::move(marks),std::move(dimension));
    }

    Spatial_nef operation(const Spatial_nef& other,int mode) const
    {
        switch (mode) {
        case 0: return Spatial_nef(nef_*other.nef_);
        case 1: return Spatial_nef(nef_+other.nef_);
        case 2: return Spatial_nef(nef_-other.nef_);
        case 3: return Spatial_nef(nef_^other.nef_);
        default: throw std::invalid_argument("Unknown Nef binary operation");
        }
    }

    Spatial_nef transform(int mode) const
    {
        switch (mode) {
        case 0: return Spatial_nef(nef_.complement());
        case 1: return Spatial_nef(nef_.interior());
        case 2: return Spatial_nef(nef_.closure());
        case 3: return Spatial_nef(nef_.boundary());
        case 4: return Spatial_nef(nef_.regularization());
        default: throw std::invalid_argument("Unknown Nef topological operation");
        }
    }
};
}

NB_MODULE(_spatial_nef,m)
{
    nb::class_<SphereLink>(m,"SphereLink").def("locate",&SphereLink::locate);
    nb::class_<Spatial_nef>(m,"SpatialNef")
        .def_static("space",&Spatial_nef::space)
        .def_static("halfspace",&Spatial_nef::halfspace)
        .def_static("from_mesh",&Spatial_nef::from_mesh)
        .def_static("from_polygon",&Spatial_nef::from_polygon)
        .def_static("from_points",&Spatial_nef::from_points)
        .def_static("from_segment",&Spatial_nef::from_segment)
        .def_static("from_polylines",&Spatial_nef::from_polylines)
        .def("is_empty",&Spatial_nef::empty)
        .def("is_space",&Spatial_nef::complete)
        .def("is_simple",&Spatial_nef::simple)
        .def("is_valid",&Spatial_nef::valid)
        .def("equals",&Spatial_nef::equal)
        .def("is_subset",&Spatial_nef::subset)
        .def("is_proper_subset",&Spatial_nef::proper_subset)
        .def("clip",&Spatial_nef::clip)
        .def("affine",&Spatial_nef::affine)
        .def("sphere_map",&Spatial_nef::sphere_map)
        .def("to_mesh",&Spatial_nef::to_mesh)
        .def("locate",&Spatial_nef::locate)
        .def("operation",&Spatial_nef::operation)
        .def("transform",&Spatial_nef::transform);
}
