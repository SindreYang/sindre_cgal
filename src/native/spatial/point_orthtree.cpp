// CGAL 自适应正交树：精确分格、网格格子与可复用查询。
#include "compas.h"
#include <CGAL/Cartesian_d.h>
#include <CGAL/Exact_rational.h>
#include <CGAL/Intersections_2/Iso_rectangle_2_Point_2.h>
#include <CGAL/Intersections_3/Iso_cuboid_3_Point_3.h>
#include <CGAL/Intersections_3/Iso_cuboid_3_Triangle_3.h>
#include <CGAL/Orthtree.h>
#include <CGAL/Orthtree_traits_face_graph.h>
#include <CGAL/Orthtree_traits_point.h>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/property_map.h>
#include <CGAL/squared_distance_2.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <optional>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

namespace {
using Mat = compas::RowMatrixXd;
using Int = compas::RowMatrixXi;
using Index = Eigen::VectorXi;
using FT = CGAL::Exact_rational;
using K = CGAL::Simple_cartesian<FT>;
using KD = CGAL::Cartesian_d<FT>;
using Point_result = std::tuple<Mat, Index, Int, Index>;
using Mesh_result = std::tuple<Mat, Index, Int, Index, Index>;
using Neighbor_result = std::tuple<Index, Eigen::VectorXd>;
constexpr int index_limit = (std::numeric_limits<int>::max)();
constexpr std::size_t expanded_node_limit = 1u << 18;
constexpr std::size_t mesh_reference_limit = 1u << 23;

template<int D>
using Point_kernel = std::conditional_t<(D<=3),K,KD>;

template<int D>
using Point_of = typename CGAL::Orthtree_traits_base<Point_kernel<D>,D>::Point_d;

template<int D>
using Points = std::vector<std::pair<Point_of<D>,int>>;

template<int D>
using Point_map = CGAL::First_of_pair_property_map<typename Points<D>::value_type>;

template<int D>
struct Bounded_point_traits : CGAL::Orthtree_traits_point<Point_kernel<D>,Points<D>,Point_map<D>,false,D> {
    using Base = CGAL::Orthtree_traits_point<Point_kernel<D>,Points<D>,Point_map<D>,false,D>;
    using Tree = CGAL::Orthtree<Bounded_point_traits<D>>;
    std::size_t& count;
    std::size_t limit;

    Bounded_point_traits(Points<D>& rows, std::size_t& count, std::size_t limit)
        : Base(rows,Point_map<D>{}),count(count),limit(limit) {}

    auto distribute_node_contents_object() const
    {
        return [this](std::size_t node, Tree& tree, const Point_of<D>& center) {
            if (count > limit - (1u<<D))
                throw std::overflow_error("Orthtree node budget exceeded");
            count += 1u<<D;
            CGAL::reassign_points(tree,this->m_point_map,node,center,tree.data(node));
        };
    }
};

template<int D>
Point_of<D> make_point(const Mat& p, Eigen::Index i)
{
    if constexpr (D==2) return {p(i,0),p(i,1)};
    else if constexpr (D==3) return {p(i,0),p(i,1),p(i,2)};
    else {
        std::array<FT,D> coords;
        for (int j=0;j<D;++j) coords[j]=FT(p(i,j));
        return Point_of<D>(D,coords.begin(),coords.end());
    }
}

template<int D, class Tree>
std::tuple<Mat,Index,Int> topology(const Tree& tree,std::size_t count)
{
    constexpr int degree=1<<D;
    Mat bounds(count,2*D);
    Index parent(count);
    Int children=Int::Constant(count,degree,-1);
    for (std::size_t n=0;n<count;++n) {
        const auto box=tree.bbox(n);
        for (int d=0;d<D;++d) {
            bounds(n,d)=CGAL::to_double((box.min)()[d]);
            bounds(n,D+d)=CGAL::to_double((box.max)()[d]);
        }
        parent(n)=n?static_cast<int>(tree.parent(n)):-1;
        if (!tree.is_leaf(n))
            for (int c=0;c<degree;++c) children(n,c)=static_cast<int>(tree.child(n,c));
    }
    if (!bounds.allFinite() || (bounds.leftCols(D).array()>bounds.rightCols(D).array()).any())
        throw std::runtime_error("Invalid Orthtree bounds");
    return {std::move(bounds),std::move(parent),std::move(children)};
}

void validate(const Mat& points,int dim,int max_depth,int bucket)
{
    if (max_depth<0 || max_depth>30 || bucket<1 || points.rows()>index_limit
        || !points.allFinite() || points.cols()!=dim)
        throw std::invalid_argument("Expected finite coordinates, depth in [0,30], and positive bucket size");
}

template<int D>
class PointTree {
    using Point = Point_of<D>;
    using Entry = typename Points<D>::value_type;
    using Traits = Bounded_point_traits<D>;
    using Tree = typename Traits::Tree;
    // CGAL 将 rows_ 原地分区，并在各节点保存迭代器；树必须最后析构。
    Points<D> rows_;
    std::size_t count_=1;
    std::optional<Tree> tree_;

    Point query_point(const Mat& q) const
    {
        validate(q,D,0,1);
        if (q.rows()!=1) throw std::invalid_argument("Expected exactly one query point");
        return make_point<D>(q,0);
    }

    static FT radius_squared(double r)
    {
        if (!std::isfinite(r) || r<0.)
            throw std::invalid_argument("radius must be finite and non-negative");
        const FT exact(r);
        return exact*exact;
    }

    Neighbor_result format(const std::vector<Entry>& found,const Point& q) const
    {
        Index ids(found.size());
        Eigen::VectorXd distances(found.size());
        for (std::size_t i=0;i<found.size();++i) {
            ids(i)=found[i].second;
            distances(i)=CGAL::to_double(CGAL::squared_distance(found[i].first,q));
            if (!std::isfinite(distances(i)))
                throw std::overflow_error("Squared distance is not representable as float64");
        }
        return {std::move(ids),std::move(distances)};
    }

public:
    PointTree(const Mat& points,int max_depth,int bucket,bool graded)
    {
        validate(points,D,max_depth,bucket);
        if (graded && D!=3) throw std::invalid_argument("Grading is supported for 3D point trees only");
        if (!points.rows()) return;
        rows_.reserve(points.rows());
        for (Eigen::Index i=0;i<points.rows();++i)
            rows_.emplace_back(make_point<D>(points,i),static_cast<int>(i));
        const auto limit=D<=3 && !graded?std::size_t(index_limit):expanded_node_limit;
        tree_.emplace(Traits(rows_,count_,limit));
        tree_->refine([&](std::size_t node,const Tree& t) {
            if (t.depth(node)>=static_cast<std::size_t>(max_depth)
                || t.data(node).size()<=static_cast<std::size_t>(bucket))
                return false;
            const auto& contents=t.data(node);
            const auto first=contents.begin();
            return !std::all_of(first,contents.end(),[&](const auto& p){return p.first==first->first;});
        });
        if constexpr (D==3)
            if (graded) tree_->grade();
    }

    PointTree(const PointTree&)=delete;
    PointTree& operator=(const PointTree&)=delete;

    Point_result get_partition() const
    {
        if (!tree_) return {Mat(0,2*D),Index(0),Int(0,1<<D),Index(0)};
        auto [bounds,parent,children]=topology<D>(*tree_,count_);
        Index leaf=Index::Constant(rows_.size(),-1);
        for (std::size_t n=0;n<count_;++n)
            if (tree_->is_leaf(n)) {
                for (const auto& entry:tree_->data(n)) {
                    if (leaf(entry.second)!=-1)
                        throw std::runtime_error("CGAL assigned a point to multiple leaves");
                    leaf(entry.second)=static_cast<int>(n);
                }
            }
        if ((leaf.array()<0).any())
            throw std::runtime_error("An input point was lost by CGAL Orthtree");
        for (const auto& entry:rows_) {
            const auto node=leaf(entry.second);
            for (int d=0;d<D;++d) {
                const auto x=CGAL::to_double(entry.first[d]);
                if (x<bounds(node,d) || x>bounds(node,D+d))
                    throw std::runtime_error("An Orthtree leaf lost a point after conversion to float64");
            }
        }
        return {std::move(bounds),std::move(parent),std::move(children),std::move(leaf)};
    }

    // 定位单独检查根格，避免 CGAL 对箱外点触发前置条件。
    Index locate(const Mat& points) const
    {
        validate(points,D,0,1);
        Index ids=Index::Constant(points.rows(),-1);
        if (!tree_) return ids;
        const auto box=tree_->bbox(tree_->root());
        for (Eigen::Index i=0;i<points.rows();++i) {
            const auto p=make_point<D>(points,i);
            bool inside=true;
            for (int d=0;d<D;++d)
                if (p[d]<(box.min)()[d] || p[d]>(box.max)()[d]) {
                    inside=false;
                    break;
                }
            if (inside) ids(i)=static_cast<int>(tree_->locate(p));
        }
        return ids;
    }

    Neighbor_result get_knn(const Mat& query,int k) const
    {
        const auto p=query_point(query);
        if (k<=0) throw std::invalid_argument("k must be positive");
        if (!tree_) return {Index(0),Eigen::VectorXd(0)};
        // numeric_limits<Exact_rational>::max() 不是无穷；从根格构造严格有理上界。
        auto box=tree_->bbox(tree_->root());
        FT bound(1);
        for (int d=0;d<D;++d) {
            const FT lower=p[d]-(box.min)()[d];
            const FT upper=p[d]-(box.max)()[d];
            bound+=(std::max)(FT(lower*lower),FT(upper*upper));
        }
        std::vector<Entry> found;
        tree_->nearest_k_neighbors_within_radius(typename Tree::Sphere(p,bound),
            (std::min)(std::size_t(k),rows_.size()),std::back_inserter(found));
        return format(found,p);
    }

    Neighbor_result get_in_radius(const Mat& query,double radius) const
    {
        const auto p=query_point(query);
        const auto radius2=radius_squared(radius);
        if (!tree_) return {Index(0),Eigen::VectorXd(0)};
        std::vector<Entry> found;
        tree_->neighbors_within_radius(typename Tree::Sphere(p,radius2),std::back_inserter(found));
        return format(found,p);
    }

    Neighbor_result get_knn_in_radius(const Mat& query,int k,double radius) const
    {
        const auto p=query_point(query);
        const auto radius2=radius_squared(radius);
        if (k<=0) throw std::invalid_argument("k must be positive");
        if (!tree_) return {Index(0),Eigen::VectorXd(0)};
        std::vector<Entry> found;
        tree_->nearest_k_neighbors_within_radius(typename Tree::Sphere(p,radius2),
            (std::min)(std::size_t(k),rows_.size()),std::back_inserter(found));
        return format(found,p);
    }

    Index get_intersected_leaves(const Mat& query,double radius) const
    {
        const auto p=query_point(query);
        const auto radius2=radius_squared(radius);
        if (!tree_) return Index(0);
        // 避开 6.2.1 的 2D traits 误取 3D functor；仍用 CGAL 的球/格谓词及原生下行。
        auto intersects=[](const typename Tree::Sphere& sphere,const typename Tree::Bbox& box) {
            if constexpr (D==2) return !K().has_on_unbounded_side_2_object()(sphere,box);
            else return !K().has_on_unbounded_side_3_object()(sphere,box);
        };
        std::vector<std::size_t> ids;
        tree_->intersected_nodes(typename Tree::Sphere(p,radius2),std::back_inserter(ids),intersects);
        std::sort(ids.begin(),ids.end());
        Index result(ids.size());
        for (std::size_t i=0;i<ids.size();++i) result(i)=static_cast<int>(ids[i]);
        return result;
    }
};

Point_result build(const Mat& p,int max_depth,int bucket)
{
    switch (p.cols()) {
        case 2: return PointTree<2>(p,max_depth,bucket,false).get_partition();
        case 3: return PointTree<3>(p,max_depth,bucket,false).get_partition();
        case 4: return PointTree<4>(p,max_depth,bucket,false).get_partition();
        case 5: return PointTree<5>(p,max_depth,bucket,false).get_partition();
        case 6: return PointTree<6>(p,max_depth,bucket,false).get_partition();
        default: throw std::invalid_argument("Expected points with dimension 2 to 6");
    }
}

Mesh_result partition_faces(const Mat& vertices,const Int& faces,int depth,int bucket,const Mat& min_extent)
{
    using Mesh = CGAL::Surface_mesh<K::Point_3>;
    using Traits = CGAL::Orthtree_traits_face_graph<Mesh,Mesh::Property_map<Mesh::Vertex_index,K::Point_3>>;
    using Tree = CGAL::Orthtree<Traits>;
    validate(vertices,3,depth,bucket);
    if (faces.cols()!=3 || faces.rows()>index_limit || min_extent.rows()!=1 || min_extent.cols()!=3
        || !min_extent.allFinite() || (min_extent.array()<0.).any())
        throw std::invalid_argument("Expected triangular faces and three finite non-negative extents");
    if (!faces.rows()) return {Mat(0,6),Index(0),Int(0,8),Index::Zero(1),Index(0)};
    if (faces.minCoeff()<0 || faces.maxCoeff()>=vertices.rows())
        throw std::invalid_argument("Face index out of range");
    if (static_cast<std::size_t>(faces.rows())>mesh_reference_limit)
        throw std::overflow_error("Orthtree face-reference budget exceeded");
    Mesh mesh;
    for (Eigen::Index i=0;i<vertices.rows();++i) mesh.add_vertex(make_point<3>(vertices,i));
    for (Eigen::Index i=0;i<faces.rows();++i) {
        Mesh::Vertex_index a(faces(i,0)),b(faces(i,1)),c(faces(i,2));
        if (a==b || b==c || c==a || CGAL::collinear(mesh.point(a),mesh.point(b),mesh.point(c)))
            throw std::invalid_argument("A triangle is degenerate");
        const auto face=mesh.add_face(a,b,c);
        if (face==Mesh::null_face())
            throw std::invalid_argument("Faces do not form a consistently oriented surface mesh");
        if (face.idx()!=static_cast<std::size_t>(i))
            throw std::runtime_error("Orthtree face IDs lost original row order");
    }

    Tree tree(mesh,mesh.points());
    const Traits::Split_predicate_node_min_extent split(std::array<FT,3>{
        FT(min_extent(0,0)),FT(min_extent(0,1)),FT(min_extent(0,2))});
    std::size_t count=1,refs=faces.rows();
    tree.refine([&](std::size_t node,const Tree& t) {
        if (t.depth(node)>=static_cast<std::size_t>(depth)
            || t.data(node).size()<=static_cast<std::size_t>(bucket) || !split(node,t))
            return false;
        const auto hits=t.data(node).size();
        if (count>expanded_node_limit-8 || hits>(mesh_reference_limit-refs)/8)
            throw std::overflow_error("Orthtree face-reference or node budget exceeded");
        count+=8;
        refs+=8*hits; // 每个面最多被同级 8 个子格引用。
        return true;
    });

    auto [bounds,parent,children]=topology<3>(tree,count);
    Index offsets=Index::Zero(count+1);
    for (std::size_t n=0;n<count;++n)
        offsets(n+1)=offsets(n)+(tree.is_leaf(n)?static_cast<int>(tree.data(n).size()):0);
    Index indices(offsets(count));
    std::vector<bool> covered(faces.rows());
    for (std::size_t n=0;n<count;++n)
        if (tree.is_leaf(n) && !tree.data(n).empty()) {
            int pos=offsets(n);
            for (const auto f:tree.data(n)) {
                covered[f.idx()]=true;
                indices(pos++)=static_cast<int>(f.idx());
            }
            std::sort(indices.data()+offsets(n),indices.data()+pos);
        }
    if (std::find(covered.begin(),covered.end(),false)!=covered.end())
        throw std::runtime_error("An input triangle was lost by CGAL Orthtree");
    return {std::move(bounds),std::move(parent),std::move(children),std::move(offsets),std::move(indices)};
}

template<int D>
void register_point_tree(nb::module_& m,const char* name)
{
    using T=PointTree<D>;
    nb::class_<T>(m,name)
        .def(nb::init<const Mat&,int,int,bool>(),"points"_a,"max_depth"_a,"max_points"_a,"graded"_a,
             nb::call_guard<nb::gil_scoped_release>())
        .def("get_partition",&T::get_partition,nb::call_guard<nb::gil_scoped_release>())
        .def("locate",&T::locate,"points"_a,nb::call_guard<nb::gil_scoped_release>())
        .def("get_knn",&T::get_knn,"query"_a,"k"_a,nb::call_guard<nb::gil_scoped_release>())
        .def("get_in_radius",&T::get_in_radius,"query"_a,"radius"_a,nb::call_guard<nb::gil_scoped_release>())
        .def("get_knn_in_radius",&T::get_knn_in_radius,"query"_a,"k"_a,"radius"_a,nb::call_guard<nb::gil_scoped_release>())
        .def("get_intersected_leaves",&T::get_intersected_leaves,"query"_a,"radius"_a,nb::call_guard<nb::gil_scoped_release>());
}
}

NB_MODULE(_point_orthtree,m)
{
    m.def("build",&build,"points"_a,"max_depth"_a,"max_points"_a,
          nb::call_guard<nb::gil_scoped_release>());
    m.def("partition_faces",&partition_faces,"vertices"_a,"faces"_a,"max_depth"_a,"max_faces"_a,"min_extent"_a,
          nb::call_guard<nb::gil_scoped_release>());
    register_point_tree<2>(m,"PointTree2");
    register_point_tree<3>(m,"PointTree3");
}
