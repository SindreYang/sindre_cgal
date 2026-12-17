// CGAL 体素近似凸覆盖，与精确 Nef 分区保持独立。
#include "convex_decomposition_contract.h"
#include "checked_mesh_query.h"
#include <CGAL/approximate_convex_decomposition.h>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <stdexcept>

namespace convex_decomposition {
namespace {
using Native_piece=std::pair<std::vector<compas::Point>,std::vector<std::array<unsigned int,3>>>;

void check_convex_piece(const V& vertices,F& faces,const Eigen::Vector3d& center,double size)
{
    try {
        orient_approximate_output(vertices,faces);
    } catch(const std::invalid_argument& error) {
        throw std::runtime_error(std::string("CGAL produced an invalid approximate hull: ")+error.what());
    }
    V scaled=(vertices.rowwise()-center.transpose())/size;
    for (Eigen::Index i=0;i<faces.rows();++i) {
        const Eigen::Vector3d a=scaled.row(faces(i,0)),b=scaled.row(faces(i,1)),c=scaled.row(faces(i,2));
        const Eigen::Vector3d n=(b-a).cross(c-a);
        const double norm=n.stableNorm();
        if (!(norm>0.) || !std::isfinite(norm))
            throw std::runtime_error("Approximate hull has a degenerate support plane");
        const auto distances=((scaled.rowwise()-a.transpose())*(n/norm)).eval();
        if (!distances.allFinite() || distances.maxCoeff()>1e-9)
            throw std::runtime_error("Approximate hull violates outward convex support planes");
    }
}
}

std::vector<Piece> approximate(VRef points,FRef faces,int max_parts,int depth,bool refit,
                               int voxels,double error,bool split_concavity)
{
    if (max_parts<1 || max_parts>256 || depth<0 || depth>10 || voxels<512 || voxels>8000000
        || !std::isfinite(error) || error<0. || error>1. || points.rows()>100000 || faces.rows()>200000)
        throw std::invalid_argument("Invalid approximate convex decomposition parameters or resource budget");
    check_input(points,faces);

    const Eigen::Vector3d span=points.colwise().maxCoeff()-points.colwise().minCoeff();
    const Eigen::Vector3d center=points.row(0);
    const double size=span.maxCoeff();
    if (!span.allFinite() || !(size>0.) || !(span.minCoeff()/size>1e-10))
        throw std::invalid_argument("Shell aspect ratio is outside the usable approximate voxel range");
    const V normalized=(points.rowwise()-center.transpose())/size;
    auto mesh=mesh_query::make_query_mesh(normalized,faces);
    std::vector<Native_piece> native;
    const std::size_t count=CGAL::approximate_convex_decomposition(mesh,std::back_inserter(native),
        CGAL::parameters::maximum_number_of_convex_volumes(static_cast<unsigned>(max_parts))
        .maximum_depth(static_cast<unsigned>(depth)).refitting(refit)
        .maximum_number_of_voxels(static_cast<unsigned>(voxels)).volume_error(error)
        .split_at_concavity(split_concavity).concurrency_tag(CGAL::Sequential_tag()));
    if (native.empty() || native.size()!=count || native.size()>std::size_t(max_parts))
        throw std::runtime_error("CGAL returned an invalid number of approximate hulls");

    std::vector<Piece> pieces;
    pieces.reserve(count);
    constexpr auto int_max=std::size_t((std::numeric_limits<int>::max)());
    for (const auto& [vertex,tri]:native) {
        if (vertex.size()<4 || tri.size()<4 || vertex.size()>int_max || tri.size()>int_max)
            throw std::runtime_error("CGAL approximate convex decomposition returned a degenerate hull");
        V p(vertex.size(),3);
        F f(tri.size(),3);
        for (std::size_t i=0;i<vertex.size();++i) {
            p.row(i)<<std::fma(size,vertex[i].x(),center.x()),
                      std::fma(size,vertex[i].y(),center.y()),
                      std::fma(size,vertex[i].z(),center.z());
        }
        for (std::size_t i=0;i<tri.size();++i)
            for (int j=0;j<3;++j) {
                if (tri[i][j]>=vertex.size())
                    throw std::runtime_error("CGAL returned an invalid approximate hull index");
                f(i,j)=static_cast<int>(tri[i][j]);
            }
        check_convex_piece(p,f,center,size);
        pieces.emplace_back(std::move(p),std::move(f));
    }
    return pieces;
}
}
