#include "reconstruction.h"
#include <CGAL/Monge_via_jet_fitting.h>
#include <CGAL/Point_set_processing_3/internal/Neighbor_query.h>
#include <boost/iterator/function_output_iterator.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>

typedef std::pair<compas::Point, compas::Vector> PointVectorPair;
typedef CGAL::Point_set_3<compas::Point, compas::Vector> PointSet;
typedef CGAL::Parallel_if_available_tag ConcurrencyTag;

std::tuple<compas::RowMatrixXd, compas::RowMatrixXi>
poisson_surface_reconstruction(
    Eigen::Ref<const compas::RowMatrixXd> points,
    Eigen::Ref<const compas::RowMatrixXd> normals,
    double sm_angle,
    double sm_radius,
    double sm_distance)
{
    if (points.cols() != 3 || normals.cols() != 3 || points.rows() < 3 ||
        points.rows() != normals.rows() || !points.allFinite() || !normals.allFinite()) {
        throw std::invalid_argument("Expected matching finite Nx3 points and normals (N >= 3)");
    }
    if ((normals.cwiseAbs().rowwise().maxCoeff().array() == 0.0).any()) {
        throw std::invalid_argument("Normals must be nonzero");
    }
    compas::Polyhedron mesh;
    std::vector<PointVectorPair> points_with_normals;

    for (int i = 0; i < points.rows(); i++)
    {
        points_with_normals.push_back(PointVectorPair(
            compas::Point(points(i, 0), points(i, 1), points(i, 2)),
            compas::Vector(normals(i, 0), normals(i, 1), normals(i, 2))));
    }

    double average_spacing = CGAL::compute_average_spacing<CGAL::Sequential_tag>(
        points_with_normals,
        static_cast<unsigned>(std::min<Eigen::Index>(6, points.rows() - 1)),
        CGAL::parameters::point_map(CGAL::First_of_pair_property_map<PointVectorPair>()));
    if (!std::isfinite(average_spacing) || average_spacing <= 0.0) {
        throw std::invalid_argument("Points must have positive finite average spacing");
    }

    const bool reconstructed = CGAL::poisson_surface_reconstruction_delaunay(
        points_with_normals.begin(),
        points_with_normals.end(),
        CGAL::First_of_pair_property_map<PointVectorPair>(),
        CGAL::Second_of_pair_property_map<PointVectorPair>(),
        mesh,
        average_spacing,
        sm_angle,
        sm_radius,
        sm_distance);
    if (!reconstructed || mesh.size_of_facets() == 0) {
        throw std::runtime_error("CGAL did not reconstruct a nonempty surface");
    }

    return compas::polyhedron_to_vertices_and_faces(mesh);
}


compas::RowMatrixXd
pointset_outlier_removal(
    Eigen::Ref<const compas::RowMatrixXd> points,
    int num_neighbors,
    double radius,
    double max_remove_percent,
    double neighbor_radius)
{
    if (points.cols()!=3 || points.rows()<2 || points.rows()>(std::numeric_limits<int>::max)()
        || !points.allFinite() || points.cwiseAbs().maxCoeff()>1e140 || num_neighbors<2
        || !std::isfinite(radius) || radius<0. || !std::isfinite(neighbor_radius)
        || neighbor_radius<0. || neighbor_radius>1e140
        || (neighbor_radius>0. && neighbor_radius*neighbor_radius==0.))
        throw std::invalid_argument("Invalid outlier points, neighbor count or radius");
    if (!std::isfinite(max_remove_percent) || max_remove_percent < 0.0 || max_remove_percent > 100.0) {
        throw std::invalid_argument("max_remove_percent must be finite and in [0, 100]");
    }

    int p = points.rows();
    std::vector<compas::Point> points_vector;

    for (int i = 0; i < p; i++)
    {
        points_vector.push_back(compas::Point(points(i, 0), points(i, 1), points(i, 2)));
    }

    const double average_spacing = CGAL::compute_average_spacing<CGAL::Sequential_tag>(points_vector, num_neighbors);
    const double threshold=radius*average_spacing;
    if (!std::isfinite(threshold*threshold))
        throw std::invalid_argument("Outlier distance threshold exceeds squared-distance range");
    const auto params=CGAL::parameters::threshold_percent(max_remove_percent).threshold_distance(threshold);
    const auto to_remove=neighbor_radius>0.
        ? CGAL::remove_outliers<CGAL::Parallel_if_available_tag>(points_vector,num_neighbors,
              params.neighbor_radius(neighbor_radius))
        : CGAL::remove_outliers<CGAL::Parallel_if_available_tag>(points_vector,num_neighbors,params);

    points_vector.erase(to_remove, points_vector.end());
    std::vector<compas::Point>(points_vector).swap(points_vector);

    std::size_t s = points_vector.size();
    compas::RowMatrixXd result(s, 3);

    for (int i = 0; i < s; i++)
    {
        result(i, 0) = (double)points_vector[i].x();
        result(i, 1) = (double)points_vector[i].y();
        result(i, 2) = (double)points_vector[i].z();
    }

    return result;
}


compas::RowMatrixXd
pointset_reduction(
    Eigen::Ref<const compas::RowMatrixXd> points,
    double spacing
    )
{

    // ======================================================================
    // Convert Eigen matrix to a vector of cgal points.
    // ======================================================================
    int p = points.rows();
    std::vector<compas::Point> points_vector;

    for (int i = 0; i < p; i++)
        points_vector.emplace_back(points.row(i)[0], points.row(i)[1], points.row(i)[2]);

    // ======================================================================
    // Simplification by voxelization.
    // ======================================================================
    double cell_size = spacing;
    auto iterator_to_first_to_remove = CGAL::grid_simplify_point_set(points_vector, cell_size);
    points_vector.erase(iterator_to_first_to_remove, points_vector.end());

    // Optional: after erase(), shrink_to_fit to trim excess capacity
    points_vector.shrink_to_fit();

    // ======================================================================
    // Convert the vector of cgal points to an Eigen matrix.
    // ======================================================================
    std::size_t s = points_vector.size();
    compas::RowMatrixXd smoothed_eigen_points(s, 3);

    for (std::size_t i = 0; i < s; i++)
        smoothed_eigen_points.row(i) << static_cast<double>(points_vector[i].x()), static_cast<double>(points_vector[i].y()), static_cast<double>(points_vector[i].z());

    return smoothed_eigen_points;


}


namespace {
void smooth_with_radius_jet(std::vector<compas::Point>& points,unsigned neighbors,double radius,
                            unsigned degree_fitting,unsigned degree_monge)
{
    using Point=compas::Point;
    using Point_map=CGAL::Identity_property_map<Point>;
    using Search=CGAL::Point_set_processing_3::internal::Neighbor_query<
        compas::Kernel,std::vector<Point>&,Point_map>;
    const Search search(points,Point_map{});
    const auto required=(degree_fitting+1)*(degree_fitting+2)/2;
    std::vector<Point> next;
    next.reserve(points.size());
    std::vector<Point> samples;

    for (const Point& query:points) {
        // Spherical KD traversal is not a kNN ordering. Native Monge fitting
        // centers its local coordinates on the first sample, so put the query
        // there explicitly. The sparse fallback must not count duplicates.
        samples.assign(1,query);
        std::set<Point> seen{query};
        const auto append_unique=[&](const Point& p) {
            if (seen.insert(p).second)
                samples.push_back(p);
        };
        search.get_points(query,neighbors,radius,boost::make_function_output_iterator(
            [&](const Point& p) {
                if (samples.size()<neighbors)
                    append_unique(p);
            }),0);
        if (samples.size()<required)
            search.get_points(query,required,0.,boost::make_function_output_iterator(append_unique),0);
        if (samples.size()<required
            || std::all_of(samples.begin()+2,samples.end(),[&](const Point& p) {
                return CGAL::collinear(samples[0],samples[1],p);
            }))
            throw std::invalid_argument("Jet radius fitting requires distinct, locally non-collinear samples");

        CGAL::Monge_via_jet_fitting<compas::Kernel> fitting;
        const auto projected=fitting(samples.cbegin(),samples.cend(),degree_fitting,degree_monge).origin();
        if (!std::isfinite(projected.x()) || !std::isfinite(projected.y()) || !std::isfinite(projected.z()))
            throw std::runtime_error("CGAL Jet radius smoothing produced a non-finite point");
        next.push_back(projected);
    }
    // All searches and fits above used the same immutable iteration snapshot.
    points.swap(next);
}
} // namespace

compas::RowMatrixXd
pointset_smoothing(
    Eigen::Ref<const compas::RowMatrixXd> points,
    int num_neighbors,
    int num_iterations,
    double neighbor_radius,
    int degree_fitting,
    int degree_monge)
{
    const bool configured=neighbor_radius!=0. || degree_fitting!=2 || degree_monge!=2;
    if (configured) {
        if (degree_fitting<1 || degree_fitting>4 || degree_monge<1 || degree_monge>degree_fitting
            || num_neighbors<2 || num_iterations<0 || !std::isfinite(neighbor_radius)
            || neighbor_radius<0. || neighbor_radius>1e100
            || (neighbor_radius>0. && neighbor_radius*neighbor_radius==0.))
            throw std::invalid_argument("Invalid Jet smoothing parameters");
        const int required=(degree_fitting+1)*(degree_fitting+2)/2;
        if (points.cols()!=3 || points.rows()<required || points.rows()>(std::numeric_limits<int>::max)()
            || !points.allFinite() || points.cwiseAbs().maxCoeff()>1e100
            || (neighbor_radius==0. && num_neighbors+1LL<required))
            throw std::invalid_argument("Jet smoothing needs sufficient finite points for the selected degree");
    }

    // ======================================================================
    // Convert Eigen matrix to a vector of cgal points.
    // ======================================================================
    int p = points.rows();
    std::vector<compas::Point> points_vector;

    for (int i = 0; i < p; i++)
        points_vector.emplace_back(points.row(i)[0], points.row(i)[1], points.row(i)[2]);
        
    // ======================================================================
    // Smooth the points, default is 24.
    // ======================================================================
    if (configured) {
        const std::set<compas::Point> unique(points_vector.begin(),points_vector.end());
        if (unique.size()!=points_vector.size()
            || std::all_of(points_vector.begin()+2,points_vector.end(),[&](const auto& p) {
                return CGAL::collinear(points_vector[0],points_vector[1],p);
            }))
            throw std::invalid_argument("Jet smoothing requires distinct and non-collinear samples");
    }
    for (int i = 0; i < num_iterations; i++) {
        if (neighbor_radius>0.)
            smooth_with_radius_jet(points_vector,
                static_cast<unsigned>((std::min)(Eigen::Index(num_neighbors),points.rows()-1)),
                neighbor_radius,static_cast<unsigned>(degree_fitting),static_cast<unsigned>(degree_monge));
        else if (configured)
            CGAL::jet_smooth_point_set<CGAL::Sequential_tag>(points_vector,
                static_cast<unsigned>((std::min)(Eigen::Index(num_neighbors),points.rows()-1)),
                CGAL::parameters::neighbor_radius(neighbor_radius)
                .degree_fitting(static_cast<unsigned>(degree_fitting)).degree_monge(static_cast<unsigned>(degree_monge)));
        else
            CGAL::jet_smooth_point_set<CGAL::Sequential_tag>(points_vector, num_neighbors);
    }

    // ======================================================================
    // Convert the vector of cgal points to an Eigen matrix
    // ======================================================================
    std::size_t s = points_vector.size();
    compas::RowMatrixXd smoothed_eigen_points(s, 3);

    for (std::size_t i = 0; i < s; i++)
        smoothed_eigen_points.row(i) << static_cast<double>(points_vector[i].x()), static_cast<double>(points_vector[i].y()), static_cast<double>(points_vector[i].z());

    if (configured && !smoothed_eigen_points.allFinite())
        throw std::runtime_error("CGAL Jet smoothing produced a non-finite point");
    return smoothed_eigen_points;

}

std::tuple<compas::RowMatrixXd, compas::RowMatrixXd>
pointset_normal_estimation(
    Eigen::Ref<const compas::RowMatrixXd> points,
    int num_neighbors,
    bool erase_unoriented,
    double neighbor_radius)
{

    // ======================================================================
    // Convert Eigen matrix to CGAL point vector pair.
    // ======================================================================
    if (points.cols() != 3 || points.rows() < 3 || !points.allFinite()) {
        throw std::invalid_argument("Expected finite Nx3 points (N >= 3)");
    }
    if (!std::isfinite(neighbor_radius) || neighbor_radius<0. || neighbor_radius>1e140
        || (neighbor_radius>0. && (neighbor_radius*neighbor_radius==0. || points.cwiseAbs().maxCoeff()>1e140)))
        throw std::invalid_argument("Invalid explicit PCA neighborhood radius");
    if (num_neighbors < 0 || num_neighbors == 1) {
        throw std::invalid_argument("neighbors must be 0 (automatic radius) or at least 2");
    }
    const unsigned k = static_cast<unsigned>(std::min<Eigen::Index>(
        num_neighbors == 0 ? 6 : num_neighbors, points.rows() - 1));
    const Eigen::Index p = points.rows();
    std::list<PointVectorPair> points_with_normals;

    for (Eigen::Index i = 0; i < p; i++)
        points_with_normals.emplace_back(PointVectorPair(
            compas::Point(points(i, 0), points(i, 1), points(i, 2)),
            compas::Vector(0, 0, 0)
        ));


    // ===========================================================================
    // Estimates normals direction.
    // Case 1 - the radius is precomputed by the average spacing.
    // Case 2 - the normals are estimated with a fixed number of neighbors.
    // ===========================================================================
    if (neighbor_radius>0.) {
        CGAL::pca_estimate_normals<ConcurrencyTag>(points_with_normals,k,
            CGAL::parameters::point_map(CGAL::First_of_pair_property_map<PointVectorPair>())
            .normal_map(CGAL::Second_of_pair_property_map<PointVectorPair>()).neighbor_radius(neighbor_radius));
    } else if (num_neighbors == 0) {

        // 用合法的邻居数估算搜索半径；不把自动模式的 0 传入 CGAL。
        double spacing
            = CGAL::compute_average_spacing<ConcurrencyTag>
            (points_with_normals, k,
            CGAL::parameters::point_map(CGAL::First_of_pair_property_map<PointVectorPair>()));
        if (!std::isfinite(spacing) || spacing <= 0.0 || !std::isfinite(2.0 * spacing)) {
            throw std::invalid_argument("Automatic radius requires positive finite average spacing");
        }

        // Then, estimate normals with a fixed radius
        CGAL::pca_estimate_normals<ConcurrencyTag> (points_with_normals, k,
                CGAL::parameters::point_map (CGAL::First_of_pair_property_map<PointVectorPair> ()).
                normal_map (CGAL::Second_of_pair_property_map<PointVectorPair> ()).
                neighbor_radius (2. * spacing)); // use 2*spacing as neighborhood radius

    } else {

        CGAL::pca_estimate_normals<ConcurrencyTag>
            (points_with_normals, k,
                CGAL::parameters::point_map (CGAL::First_of_pair_property_map<PointVectorPair> ()).
                normal_map (CGAL::Second_of_pair_property_map<PointVectorPair> ()));
    }

    // ===========================================================================
    // Orients normals, give at least 3 points to make a plane.
    // ===========================================================================
    std::list<PointVectorPair>::iterator unoriented_points_begin =
        CGAL::mst_orient_normals (points_with_normals, k,
            CGAL::parameters::point_map (CGAL::First_of_pair_property_map<PointVectorPair> ()).
            normal_map (CGAL::Second_of_pair_property_map<PointVectorPair> ()));

    // ===========================================================================
    // Optional: delete points with an unoriented normal.
    // ===========================================================================
    if(erase_unoriented)
        points_with_normals.erase (unoriented_points_begin, points_with_normals.end ());

    // ===========================================================================
    // Convert CGAL normals vector pair to Eigen matrix.
    // ===========================================================================

    std::size_t s = points_with_normals.size();
    compas::RowMatrixXd eigen_points(s, 3);
    compas::RowMatrixXd eigen_vectors(s, 3);

    std::size_t i = 0;
    for (const auto& e : points_with_normals) {
        eigen_points.row(i) << static_cast<double>(e.first.x()), static_cast<double>(e.first.y()), static_cast<double>(e.first.z());
        eigen_vectors.row(i) << static_cast<double>(e.second.x()), static_cast<double>(e.second.y()), static_cast<double>(e.second.z());
        i++;
    }

    return std::make_tuple(eigen_points, eigen_vectors);

}

NB_MODULE(_reconstruction, m) {

    m.def(
        "poisson_surface_reconstruction",
        &poisson_surface_reconstruction,
        "Perform Poisson surface reconstruction on an oriented pointcloud with normals",
        "points"_a,
        "normals"_a,
        "sm_angle"_a = 20.0,
        "sm_radius"_a = 30.0,
        "sm_distance"_a = 0.375
    );

    m.def(
        "pointset_outlier_removal",
        &pointset_outlier_removal,
        "Remove outliers from a pointcloud",
        "points"_a,
        "num_neighbors"_a,
        "radius"_a,
        "max_remove_percent"_a = 100.0,
        "neighbor_radius"_a = 0.0
    );

    m.def(
        "pointset_reduction",
        &pointset_reduction,
        "Reduce number of points using grid simplification",
        "points"_a,
        "spacing"_a = 2.0
    );

    m.def(
        "pointset_smoothing",
        &pointset_smoothing,
        "Smooth a pointcloud using jet smoothing",
        "points"_a,
        "num_neighbors"_a = 8,
        "num_iterations"_a = 1,
        "neighbor_radius"_a = 0.0,
        "degree_fitting"_a = 2,
        "degree_monge"_a = 2
    );

    m.def(
        "pointset_normal_estimation",
        &pointset_normal_estimation,
        "Estimate pointcloud normals and orient them",
        "points"_a,
        "num_neighbors"_a = 8,
        "erase_unoriented"_a = true,
        "neighbor_radius"_a = 0.0
    );
}
