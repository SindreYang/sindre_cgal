"""凹环的原始索引、面积守恒、非重叠切分及失效输入。"""
import numpy as np
import pytest

from compas_cgal.planar_polygons import partition_polygon, polygon_boolean

CONCAVE = np.array([[0, 0], [4, 0], [4, 1], [2, 1], [2, 3], [4, 3],
                    [4, 4], [0, 4], [0, 3], [1, 3], [1, 1], [0, 1]])


def area(poly):
    return (poly[:, 0] @ np.roll(poly[:, 1], -1) - poly[:, 1] @ np.roll(poly[:, 0], -1))/2


@pytest.mark.parametrize("method", ["convex", "greene", "optimal_convex", "y_monotone"])
@pytest.mark.parametrize("reverse", [False, True])
def test_partition_geometry(method, reverse):
    ring = CONCAVE[::-1] if reverse else CONCAVE
    ring = np.vstack([ring, ring[:1]])
    ids = partition_polygon(ring, method=method)
    assert len(ids) >= 2
    parts = []
    for idx in ids:
        assert idx.dtype.kind == "i" and idx.ndim == 1
        assert 0 <= idx.min() <= idx.max() < len(ring)-1
        poly = ring[idx]
        assert area(poly) > 0
        if method != "y_monotone":
            d = np.roll(poly, -1, axis=0) - poly
            shift = np.roll(d, -1, axis=0)
            assert np.all(d[:, 0]*shift[:, 1] - d[:, 1]*shift[:, 0] >= 0)
        parts.append(poly)
    assert sum(area(p) for p in parts) == abs(area(ring))
    for i,p in enumerate(parts):
        for q in parts[:i]:
            assert polygon_boolean([[p]], [[q]], operation="intersection") == []


def test_optimal_single_piece_for_convex():
    assert len(partition_polygon([[0,0],[3,0],[4,2],[0,2]],method="optimal_convex")) == 1


@pytest.mark.parametrize("ring", [
    [[0,0],[2,2],[0,2],[2,0]], [[0,0],[1,1],[3,3]], [[0,0],[1,1],[1,np.nan]],
])
def test_invalid_ring(ring):
    with pytest.raises(ValueError):
        partition_polygon(ring)
