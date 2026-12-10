// 周期 Delaunay 共用的单位格、原始行号和整数周期偏移转换。
#pragma once
#include "compas.h"
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <array>
#include <limits>
#include <map>

namespace periodic {
using K=CGAL::Exact_predicates_exact_constructions_kernel;
using Matrix=compas::RowMatrixXd;
using Indices=compas::RowMatrixXi;

template<int D, class Point, class Less>
auto read(const Matrix& rows,const Matrix& origin,double period)
{
    if (rows.cols()!=D || rows.rows()==0 || rows.rows()>(std::numeric_limits<int>::max)() ||
        !rows.allFinite() || origin.cols()!=D || origin.rows()!=1 || !origin.allFinite() ||
        !(period>0) || !std::isfinite(period))
        throw std::invalid_argument("Expected finite nonempty points, finite origin and positive finite period");
    std::vector<Point> points;
    std::map<Point,int,Less> ids;
    const K::FT side(period);
    for (Eigen::Index i=0;i<rows.rows();++i) {
        std::array<K::FT,D> c;
        for (int j=0;j<D;++j) {
            c[j]=(K::FT(rows(i,j))-K::FT(origin(0,j)))/side;
            if (c[j]<0 || c[j]>=1) throw std::invalid_argument("Point outside half-open periodic cell");
        }
        const auto p=std::make_from_tuple<Point>(c);
        if (!ids.emplace(p,static_cast<int>(i)).second)
            throw std::invalid_argument("Duplicate periodic point");
        points.push_back(p);
    }
    return std::make_pair(std::move(points),std::move(ids));
}

template<int D,class It,class Ids>
std::tuple<Indices,Indices> write(It begin,It end,const Ids& ids,std::size_t count)
{
    if (count>static_cast<std::size_t>((std::numeric_limits<int>::max)()))
        throw std::overflow_error("Too many periodic simplices");
    Indices index(count,D+1),offset(count,(D+1)*D);
    Eigen::Index i=0;
    for (auto it=begin;it!=end;++it,++i) {
        if (i>=index.rows()) throw std::runtime_error("Unexpected periodic simplex count");
        const auto cell=*it;
        for (int j=0;j<=D;++j) {
            index(i,j)=ids.at(cell[j].first);
            for (int k=0;k<D;++k) offset(i,j*D+k)=cell[j].second[k];
        }
    }
    if (i!=index.rows()) throw std::runtime_error("Unexpected periodic simplex count");
    return {std::move(index),std::move(offset)};
}
}
