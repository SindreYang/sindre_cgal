"""CGAL v6.2.1 二维官方用例的无界面 Python 对照。

固定整数/有理坐标取自注明的官方示例；独立 Fraction 计算提供断言。
测试公开 NumPy 契约，不用底层指针身份或非唯一三角形遍历顺序作为判据。
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations

import numpy as np
import pytest

from compas_cgal.circular_arrangement import CircularArrangement2
from compas_cgal.polygon_queries import classify_points_in_polygon, get_polygon_properties
from compas_cgal.segment_arrangement import SegmentArrangement2


def _cross(u, v):
    return u[0] * v[1] - u[1] * v[0]


def _sub(a, b):
    return a[0] - b[0], a[1] - b[1]


def _orient(a, b, c):
    return _cross(_sub(b, a), _sub(c, a))


def _exact_incircle(a, b, c, d):
    points = [_sub(p, d) for p in (a, b, c)]
    return sum((x*x+y*y)*_cross(points[(i+1)%3], points[(i+2)%3])
               for i, (x, y) in enumerate(points))


def _undirected_edges(faces):
    return Counter(tuple(sorted((int(a), int(b))))
                   for face in faces for a, b in zip(face, np.roll(face, -1)))


# Triangulation_2/data/triangulation_prog1.cin: 官方走无穷顶点邻环；
# Python 只返回有限面，所以从单侧边恢复同一有限凸包。
OFFICIAL_TRI_POINTS = [(1,0), (3,2), (4,5), (9,8), (7,4), (5,2), (6,3), (10,1)]


def test_official_triangulation_hull_and_exact_empty_circumcircle():
    from compas_cgal.triangulation import delaunay_triangulation

    points = OFFICIAL_TRI_POINTS
    faces = delaunay_triangulation(np.asarray(points))
    assert set(faces.flat) == set(range(len(points)))
    assert len(faces) == len({tuple(sorted(f)) for f in faces})
    for face in faces:
        a, b, c = (points[i] for i in face)
        assert _orient(a, b, c) > 0
        assert all(_exact_incircle(a,b,c,d) <= 0 for d in points)
    edges = _undirected_edges(faces)
    hull = {edge for edge,count in edges.items() if count==1}
    expected_hull = {
        (i,j) for i,j in combinations(range(len(points)),2)
        if min(_orient(points[i],points[j],p) for p in points)>=0
        or max(_orient(points[i],points[j],p) for p in points)<=0
    }
    assert hull == expected_hull
    assert set(edges.values()) <= {1, 2}
    assert len(points)-len(edges)+len(faces)==1


@pytest.mark.parametrize("points", [[], [(0,0)], [(0,0),(1,0)], [(0,0),(1,0),(3,0),(1,0)]])
def test_official_low_dimension_has_no_finite_faces(points):
    from compas_cgal.triangulation import delaunay_triangulation

    # Triangulation_2/low_dimensional.cpp 低维没有可返回的有限三角形。
    assert delaunay_triangulation(np.array(points, dtype=float).reshape(-1,2)).shape == (0,3)


@pytest.mark.parametrize("presplit", [False, True])
@pytest.mark.parametrize("conforming", [False, True])
def test_official_cdt_hierarchy_grid_preserves_domain_and_all_constraints(presplit, conforming):
    from compas_cgal.triangulation import (
        constrained_delaunay_triangulation, conforming_delaunay_triangulation,
    )

    # constrained_hierarchy_plus.cpp 的 5×5 交叉网格有 60 条子约束。
    split = [[(x,y) for x in range(7)] for y in range(1,6)]
    split += [[(x,y) for y in range(7)] for x in range(1,6)]
    curves = split if presplit else [[line[0], line[-1]] for line in split]
    bound = [(0,0),(6,0),(6,6),(0,6)]
    fn = conforming_delaunay_triangulation if conforming else constrained_delaunay_triangulation
    points, faces = fn(bound, curves=curves)
    assert np.all(points[:,2] == 0)
    xy = [tuple(x) for x in points[:,:2]]
    assert set(xy) == {(x,y) for x in range(7) for y in range(7)}
    mesh_edges = {tuple(sorted((xy[a],xy[b]))) for a,b in _undirected_edges(faces)}
    subconstraints = {tuple(sorted((a,b))) for line in split for a,b in zip(line,line[1:])}
    assert len(subconstraints) == 60 and mesh_edges.issuperset(subconstraints)
    assert len(faces)==72
    signed_twice_area = [_orient(*(xy[i] for i in face)) for face in faces]
    assert set(signed_twice_area) == {1} and sum(signed_twice_area) == 72


@pytest.mark.parametrize("factory_name", ["constrained_delaunay_triangulation", "conforming_delaunay_triangulation"])
def test_cdt_closed_curve_not_hole_and_numpy_points(factory_name):
    from compas_cgal import triangulation

    fn = getattr(triangulation, factory_name)
    boundary = np.array([(0,0),(6,0),(6,6),(0,6)])
    hole = np.array([(2,2),(4,2),(4,4),(2,4)])
    closed = np.vstack([hole,hole[:1]])
    cases = [
        ({}, 36),
        ({"points": np.array([(1,1),(5,5)])}, 36),
        ({"curves": np.array([closed],dtype=float)}, 36),
        ({"holes": np.array([hole],dtype=float)}, 32),
        ({"holes": [hole], "curves": [[(0,3),(6,3)]]}, 32),
        ({"curves": [closed,[(0,3),(6,3)]]}, 36),
        ({"holes": [hole], "curves": [closed]}, 32),
    ]
    for kwargs, expected_area in cases:
        vertices, faces = fn(boundary, **kwargs)
        xy = [tuple(x) for x in vertices[:,:2]]
        areas = [_orient(*(xy[i] for i in face)) for face in faces]
        assert min(areas) > 0
        assert sum(areas)/2 == pytest.approx(expected_area)
        mesh_edges = {(xy[a],xy[b]) for a,b in _undirected_edges(faces)}
        if "points" in kwargs:
            assert all(tuple(p) in xy for p in kwargs["points"])
        if "curves" in kwargs and any(len(t)==5 for t in kwargs["curves"]):
            # 交点或 conforming 插点可把约束拆细；独立检查每条环边都铺满。
            for a,b in zip(closed,closed[1:]):
                intervals = []
                axis = int(a[0]==b[0])
                low,high = sorted([a[axis],b[axis]])
                for u,v in mesh_edges:
                    if _orient(a,b,u)==0 and _orient(a,b,v)==0:
                        start,end = sorted([u[axis],v[axis]])
                        if low<=start<end<=high:
                            intervals.append((start,end))
                assert sum(y-x for x,y in intervals)==pytest.approx(high-low)


# Arrangement_on_surface_2/aggregated_insertion.cpp; 交点并非都能用浮点精确表示。
OFFICIAL_SEGMENTS = [((1,0),(2,4)), ((5,0),(5,5)), ((1,0),(5,3)),
                     ((0,2),(6,0)), ((3,0),(5,5))]


def _intersection_network(segments):
    src = [(tuple(Fraction(q) for q in a),tuple(Fraction(q) for q in b)) for a,b in segments]
    cuts = [{a,b} for a,b in src]
    for (i,(a,b)),(j,(c,d)) in combinations(enumerate(src),2):
        u,v = _sub(b,a),_sub(d,c)
        det = _cross(u,v)
        if not det:
            continue
        ta,tb = _cross(_sub(c,a),v)/det,_cross(_sub(c,a),u)/det
        if 0 <= ta <= 1 and 0 <= tb <= 1:
            hit = a[0]+ta*u[0],a[1]+ta*u[1]
            cuts[i].add(hit)
            cuts[j].add(hit)
    return cuts


def test_official_aggregated_arrangement_exact_source_network():
    arrangement = SegmentArrangement2(OFFICIAL_SEGMENTS)
    t = arrangement.get_geometry()
    expected = _intersection_network(OFFICIAL_SEGMENTS)
    distinct = sorted(set.union(*expected))
    assert len(distinct) == len(t.vertices) == 13
    assert (len(t.halfedges)//2,t.face_count) == (16,5)
    np.testing.assert_allclose(sorted(map(tuple,t.vertices)), np.asarray(distinct,dtype=float), rtol=0, atol=5e-15)
    for source in range(len(expected)):
        source_edges = [i for i in range(len(t.halfedges)//2)
                        if source in t.edge_sources[t.edge_source_offsets[i]:t.edge_source_offsets[i+1]]]
        edges = [[tuple(q) for q in t.vertices[t.halfedges[2*i,:2]]] for i in source_edges]
        assert len(edges) == len(expected[source])-1
        observed = sorted(set(p for e in edges for p in e))
        np.testing.assert_allclose(observed, np.asarray(sorted(expected[source]),dtype=float), rtol=0, atol=5e-15)
    locations, offs, sources = arrangement.locate([[1,0],[5,3],[5,4],[-1,-1]])
    np.testing.assert_array_equal(locations[:,0], [0,0,1,2])
    assert locations[-1,1] == 0
    assert [sources[a:b].tolist() for a,b in zip(offs,offs[1:])] == [[0,2],[1,2],[1],[]]


def test_rational_subset_of_official_mixed_curves():
    # circular_arcs.cpp 同一 C1/C2/C3/C7；整圆用两个有理点三元组表达。
    # C4/C5/C6 的无理端点不是这个公开三点构造契约的可表达输入。
    segments = [[[-2,-2],[2,2]]]
    arcs = [[(1,-1),(1,1),(-1,1)], [(-1,1),(-1,-1),(1,-1)],
            [(3.5,3),(2,4.5),(0.5,3)], [(0.5,3),(2,1.5),(3.5,3)],
            [(0,5),(3,4),(5,0)]]
    arrangement = CircularArrangement2(segments=segments, arcs=arcs)
    t = arrangement.get_geometry()
    assert (len(t.vertices),len(t.edge_kinds),t.face_count) == (15,18,5)
    assert set(t.edge_kinds) == {-1,0,1}
    assert len(t.vertices)-len(t.edge_kinds)+t.face_count == 2
    m = len(t.halfedges)
    np.testing.assert_array_equal(t.halfedges[t.halfedges[:,2],2], np.arange(m))
    np.testing.assert_array_equal(t.halfedges[t.halfedges[:,3],4], np.arange(m))
    dims, offsets, sources = arrangement.locate([[1,1],[-1,-1],[3,4],[2,3],[7,7]])
    np.testing.assert_array_equal(dims[:,0], [0,0,1,2,2])
    assert dims[-1,1] == 0 and dims[-2,1] != 0
    assert [sources[a:b].tolist() for a,b in zip(offsets,offsets[1:])] == [[0,1],[0,2],[5],[],[]]


def test_official_polygon_properties_side_queries_plus_one_ulp_oracle():
    # Polygon/polygon_algorithms.cpp: 官方凹四边形，平移、顺逆时针与
    # y=0 两侧的单 ULP 验证，不能被容差吸附成边界。
    ring = np.array([(0,0),(5.1,0),(1,1),(0.5,6)])
    q = [(0.5,0.5),(1.5,2.5),(2.5,0),
         (2.5,np.nextafter(0.0,1.0)), (2.5,np.nextafter(0.0,-1.0))]
    expected = [1,-1,0,1,-1]
    a = get_polygon_properties(ring)
    b = get_polygon_properties(ring[::-1])
    assert a.is_simple and not a.is_convex and a.orientation == 1
    assert b.is_simple and not b.is_convex and b.orientation == -1
    assert a.signed_area == -b.signed_area == 5.3
    np.testing.assert_array_equal(classify_points_in_polygon(ring, q), expected)
    np.testing.assert_array_equal(classify_points_in_polygon(ring[::-1], q), expected)


def test_official_arrangement_construction_14_overlap_multiplicity():
    # Arrangement_on_surface_2/test/.../test_construction/segments/test14.txt。
    s = [[(0,0),(10,0)], [(5,0),(5,10)], [(5,-5),(5,5)],
         [(5,-5),(5,5)], [(5,-3),(5,3)]]
    arrangement = SegmentArrangement2(s)
    t = arrangement.get_geometry()
    assert (len(t.vertices),len(t.halfedges)//2,t.face_count) == (8,7,1)
    multiplicity = {
        tuple(sorted(map(tuple,t.vertices[t.halfedges[2*i,:2]]))):
            len(t.edge_sources[t.edge_source_offsets[i]:t.edge_source_offsets[i+1]])
        for i in range(7)
    }
    assert multiplicity == {
        ((0,0),(5,0)):1, ((5,0),(10,0)):1, ((5,-5),(5,-3)):2,
        ((5,-3),(5,0)):3, ((5,0),(5,3)):4, ((5,3),(5,5)):3, ((5,5),(5,10)):1,
    }


@pytest.mark.parametrize("ring,expected", [
    ([(0,0),(1,0),(2,0),(2,1),(0,1)], True),
    ([(0,0),(1,0),(2,0),(2,-1),(2,1),(0,1)], False),
    ([(0,3),(1,3),(1,4),(3,4),(3,2),(2,3.5),(2,3),(1.5,3.5),(1,2),
      (4,1),(7,3),(6,5),(4,2),(4.5,2),(4,1.5),(3.5,3),(3.5,4.5),(4,5),(0,5)], True),
])
def test_official_polygon_simplicity_cases_2_3_and_12(ring, expected):
    # Polygon/test/Polygon/data/simple{2,3,12}.dat：共线、反折、复杂简单环。
    assert get_polygon_properties(ring).is_simple == expected
    assert get_polygon_properties(ring[::-1]).is_simple == expected
    if not expected:
        with pytest.raises(ValueError):
            classify_points_in_polygon(ring, [(0,0)])


def test_official_polygon_issue_7934_long_collinear_boundary():
    # issue7934.cpp 使用 200000 个共线点。常规回归取 20000；仍验证真实
    # 长轮廓而非只留三个角点，独立精确三角形面积公式不依赖 CGAL。
    base = np.arange(20_000, dtype=float) * 1.04663
    ring = np.vstack([np.column_stack([base,np.zeros_like(base)]), [3.1415,3.1415]])
    expected = float(Fraction(base[-1])*Fraction(3.1415)/2)
    t = get_polygon_properties(ring)
    assert t.is_simple and t.is_convex and t.orientation == 1
    assert t.signed_area == pytest.approx(expected, rel=2e-15)
    assert get_polygon_properties(ring[::-1]).signed_area == pytest.approx(-expected, rel=2e-15)


@pytest.mark.parametrize("optimized", [False,True])
@pytest.mark.parametrize("split_hole", [False,True])
def test_refined_mesh_concave_hole_and_components_preserve_area(optimized, split_hole):
    from compas_cgal.triangulation import refined_delaunay_mesh

    # 凹 U 孔的顶点均值在缺口里，不是孔内点；一条横约束将孔分为多个分量。
    boundary = np.array([(0,0),(6,0),(6,6),(0,6)])
    hole = np.array([(1,1),(5,1),(5,5),(4,5),(4,2),(2,2),(2,5),(1,5)])
    curves = np.array([[(0,3),(6,3)]]) if split_hole else None
    vertices,faces = refined_delaunay_mesh(
        boundary, holes=np.array([hole]), curves=curves, points=np.array([(3,4)]),
        maxlength=0.90, is_optimized=optimized,
    )
    xy = vertices[:,:2]
    assert len(faces) > 12
    tri = xy[faces]
    centers = tri.mean(axis=1)
    assert np.all(classify_points_in_polygon(hole, centers)==-1)
    areas = [_orient(*face) for face in tri]
    assert min(areas)>0
    assert sum(areas)/2==pytest.approx(26, abs=1e-10)
    if split_hole:
        intervals = []
        for a,b in _undirected_edges(faces):
            if xy[a,1] == xy[b,1] == 3:
                intervals.append(sorted([xy[a,0],xy[b,0]]))
        assert sum(b-a for a,b in intervals)==pytest.approx(4)
        assert not any(min(b,2)>max(a,1) or min(b,5)>max(a,4) for a,b in intervals)


_CDT_FACTORIES = ("constrained_delaunay_triangulation", "conforming_delaunay_triangulation",
                  "refined_delaunay_mesh")
_OUTER_RECTANGLE = [(0,0),(6,0),(6,6),(0,6)]
_HOLE_RECTANGLE = [(1,1),(3,1),(3,3),(1,3)]


@pytest.mark.parametrize("factory_name", _CDT_FACTORIES)
@pytest.mark.parametrize("boundary, holes, message", [
    (_OUTER_RECTANGLE, [[(7,1),(8,1),(8,2),(7,2)]], "strictly inside"),
    (_OUTER_RECTANGLE, [[(0,2),(1,1),(2,2),(1,3)]], "cross or touch"),
    (_OUTER_RECTANGLE, [[(0,1),(2,1),(2,2),(0,2)]], "cross or touch"),
    (_OUTER_RECTANGLE, [[(-1,1),(2,1),(2,2),(-1,2)]], "cross or touch"),
    (_OUTER_RECTANGLE, [_HOLE_RECTANGLE, [(2,2),(4,2),(4,4),(2,4)]], "cross or touch"),
    (_OUTER_RECTANGLE, [_HOLE_RECTANGLE, [(3,3),(4,3),(4,4),(3,4)]], "cross or touch"),
    (_OUTER_RECTANGLE, [_HOLE_RECTANGLE, [(3,1),(4,1),(4,2),(3,2)]], "cross or touch"),
    (_OUTER_RECTANGLE, [_HOLE_RECTANGLE, _HOLE_RECTANGLE[::-1]], "cross or touch"),
    (_OUTER_RECTANGLE, [_HOLE_RECTANGLE, [(1.5,1.5),(2,1.5),(2,2),(1.5,2)]], "contain"),
    # 四个顶点都在凹外环内，但孔边穿过外环缺口，不可只检查单点。
    ([(0,0),(6,0),(6,6),(4,6),(4,2),(2,2),(2,6),(0,6)],
     [[(1,3),(5,3),(5,4),(1,4)]], "cross or touch"),
])
def test_cdt_reject_overlapping_nested_touching_or_external_holes(factory_name, boundary, holes, message):
    from compas_cgal import triangulation

    with pytest.raises(ValueError, match=message):
        getattr(triangulation,factory_name)(boundary,holes=holes)


@pytest.mark.parametrize("factory_name", _CDT_FACTORIES)
def test_cdt_disjoint_holes_with_overlapping_bounding_boxes(factory_name):
    from compas_cgal import triangulation

    holes = [[(1,1),(4,1),(1,4)], [(4,4),(2,4),(4,2)]]
    v,f = getattr(triangulation,factory_name)(_OUTER_RECTANGLE, holes=holes)
    triangles = v[f,:2]
    assert sum(_orient(*p) for p in triangles)/2 == pytest.approx(29.5, abs=1e-10)
    for h in holes:
        assert np.all(classify_points_in_polygon(h,triangles.mean(axis=1))==-1)


def test_exact_cdt_rejects_face_collapsing_after_float64_conversion():
    from compas_cgal.triangulation import constrained_delaunay_triangulation

    # 交点在 y=1+2^-54，单独的三顶点依然可区分，但舍入会压平三角面。
    above = np.nextafter(1.,np.inf)
    boundary = [(-4,0),(4,0),(4,2),(-4,2)]
    curves = [[(-1.,1.),(1.,1.)], [(-1.,1.),(3.,above)], [(1.,1.),(-3.,above)]]
    with pytest.raises(OverflowError,match="nondegenerate"):
        constrained_delaunay_triangulation(boundary,curves=curves)
