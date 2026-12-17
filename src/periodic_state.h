// 周期有状态剖分共享：精确归一化、稳定行号和周期副本输出。
#pragma once
#include "periodic_delaunay.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace periodic {

template<int D, class Point, class Less>
class SiteTable {
    std::array<K::FT,D> origin_{};
    K::FT period_;
    std::map<Point,int,Less> ids_;
    std::map<int,Point> points_;
    int next_=0;
public:
    SiteTable(const Matrix& origin, double period):period_(checked_period(period))
    {
        if (origin.rows()!=1 || origin.cols()!=D || !origin.allFinite())
            throw std::invalid_argument("Expected finite periodic origin of matching dimension");
        for (int a=0;a<D;++a) origin_[a]=K::FT(origin(0,a));
    }

    static double checked_period(double period)
    {
        if (!std::isfinite(period) || !(period>0))
            throw std::invalid_argument("Expected a positive finite period");
        return period;
    }

    Point point(const Matrix& rows, Eigen::Index row=0) const
    {
        if (rows.cols()!=D || row<0 || row>=rows.rows())
            throw std::invalid_argument("Expected a coordinate of matching periodic dimension");
        std::array<K::FT,D> values;
        for (int a=0;a<D;++a) {
            const auto x=rows(row,a);
            if (!std::isfinite(x)) throw std::invalid_argument("Expected finite periodic coordinates");
            values[a]=(K::FT(x)-origin_[a])/period_;
            if (values[a]<0 || values[a]>=1)
                throw std::invalid_argument("Point outside half-open periodic cell");
        }
        return std::make_from_tuple<Point>(values);
    }

    void check_new(const Point& point) const
    {
        if (ids_.contains(point)) throw std::invalid_argument("Duplicate periodic point");
    }
    int add(const Point& point)
    {
        check_new(point);
        if (next_==(std::numeric_limits<int>::max)())
            throw std::overflow_error("Periodic point ID capacity exhausted");
        const auto [it,inserted]=ids_.emplace(point,next_);
        (void)inserted;
        try { points_.emplace(next_,point); }
        catch (...) { ids_.erase(it); throw; }
        return next_++;
    }
    const auto& entries() const { return points_; }
    const Point& get(int id) const
    {
        const auto it=points_.find(id);
        if (it==points_.end()) throw std::invalid_argument("Unknown periodic point ID");
        return it->second;
    }
    int id(const Point& point) const
    {
        const auto it=ids_.find(point);
        if (it==ids_.end()) throw std::logic_error("CGAL emitted an unknown periodic point");
        return it->second;
    }
    void erase(int id)
    {
        ids_.erase(get(id));
        points_.erase(id);
    }
    void move(int id,const Point& old,const Point& point)
    {
        check_new(point);
        ids_.emplace(point,id);
        points_.at(id)=point;
        ids_.erase(old);
    }
    template<class Offset>
    Point lift(const Point& point,const Offset& shift) const
    {
        std::array<K::FT,D> values;
        for (int a=0;a<D;++a) values[a]=point[a]+K::FT(shift[a]);
        return std::make_from_tuple<Point>(values);
    }
    double physical(const Point& point,int axis) const
    {
        const auto value=CGAL::to_double(origin_[axis]+point[axis]*period_);
        if (!std::isfinite(value)) throw std::overflow_error("Periodic dual coordinate exceeds float64");
        return value;
    }
    K::FT weight(double weight) const
    {
        const auto limit=period_*period_/K::FT(64);
        if (!std::isfinite(weight) || weight<0 || K::FT(weight)>=limit)
            throw std::invalid_argument("Periodic weight must satisfy 0 <= weight < period**2 / 64");
        return K::FT(weight)/(period_*period_);
    }
};

template<int D,int N>
class PackedSimplices {
    std::vector<std::array<int,N*(D+1)>> rows_;
public:
    template<class Cell,class Id>
    void append(const Cell& cell,Id id)
    {
        if (rows_.size()>=static_cast<std::size_t>((std::numeric_limits<int>::max)()))
            throw std::overflow_error("Too many periodic simplices");
        std::array<int,N*(D+1)> row;
        for (int i=0;i<N;++i) {
            row[i]=id(cell[i].first);
            for (int a=0;a<D;++a) row[N+D*i+a]=cell[i].second[a];
        }
        rows_.push_back(row);
    }
    std::tuple<Indices,Indices> finish() const
    {
        const auto n=static_cast<Eigen::Index>(rows_.size());
        Indices ids(n,N), offsets(n,D*N);
        for (Eigen::Index i=0;i<n;++i) {
            std::copy_n(rows_[i].begin(),N,ids.data()+i*N);
            std::copy_n(rows_[i].begin()+N,D*N,offsets.data()+i*D*N);
        }
        return {std::move(ids),std::move(offsets)};
    }
};

template<class Tri>
typename Tri::Iterator_type iterator_mode(int value)
{
    switch (value) {
    case 0: return Tri::UNIQUE;
    case 1: return Tri::STORED;
    case 2: return Tri::UNIQUE_COVER_DOMAIN;
    case 3: return Tri::STORED_COVER_DOMAIN;
    default: throw std::invalid_argument("Unknown periodic iterator mode");
    }
}

} // namespace periodic
