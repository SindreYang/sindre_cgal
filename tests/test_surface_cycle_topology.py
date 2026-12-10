"""闭曲面边环的可收缩性、最短边数与拓扑约束回归。"""

import numpy as np
import pytest

from compas_cgal.surface_cycle_topology import SurfaceCycleTopology


def torus(m=8, n=6):
    vertices = []
    faces = []
    for i in range(m):
        for j in range(n):
            u, v = 2*np.pi*i/m, 2*np.pi*j/n
            vertices.append([(3+np.cos(v))*np.cos(u), (3+np.cos(v))*np.sin(u), np.sin(v)])
            a, b = i*n+j, ((i+1) % m)*n+j
            c, d = ((i+1) % m)*n+(j+1) % n, i*n+(j+1) % n
            faces.extend([[a, b, c], [a, c, d]])
    return np.array(vertices), np.array(faces)


def sphere():
    return np.vstack((np.zeros((1, 3)), np.eye(3))), np.array([[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]])


def assert_edge_cycle(faces, cycle):
    assert cycle.dtype == np.int32
    assert cycle[0] == cycle[-1]
    edges = {tuple(sorted((a, b))) for face in faces for a, b in zip(face, np.roll(face, 1))}
    assert all(tuple(sorted((a, b))) in edges for a, b in zip(cycle[:-1], cycle[1:]))


def test_sphere_cycles_contract_and_global_or_based_no_solution():
    v, f = sphere()
    top = SurfaceCycleTopology(v, f)
    assert top.is_contractible([0]) and top.is_contractible([1, 2, 1])
    assert top.is_contractible([1, 2, 3, 1])
    for base in [None, 0, 3]:
        cycle = top.get_shortest_noncontractible_cycle(base_vertex=base)
        assert cycle.shape == (0,) and cycle.dtype == np.int32


def test_two_independent_windings_and_mesh_face():
    m, n = 8, 6
    v, f = torus(m, n)
    top = SurfaceCycleTopology(v, f)
    assert top.is_contractible(np.r_[f[0], f[0, 0]])
    meridian = np.r_[np.arange(n), 0]
    longitude = np.r_[np.arange(0, len(v), n), 0]
    for nontrivial in [meridian, longitude, meridian[::-1], longitude[::-1]]:
        assert not top.is_contractible(nontrivial)
    assert top.is_contractible(np.r_[meridian, meridian[-2::-1]])


@pytest.mark.parametrize("base", [None, 0, 17, 47])
def test_torus_exact_edge_width_and_based_path(base):
    m, n = 8, 6
    v, f = torus(m, n)
    top = SurfaceCycleTopology(v, f)
    cycle = top.get_shortest_noncontractible_cycle(base_vertex=base)
    # 周期网格中每条边沿每个参数轴最多走一步，非零绕数至少需 min(m,n) 步。
    assert len(cycle) == min(m, n) + 1
    if base is not None:
        assert cycle[0] == base
    assert_edge_cycle(f, cycle)
    assert not top.is_contractible(cycle)


def test_abstract_geometry_only_and_no_input_changes():
    v, f = torus()
    original_v, original_f = v.copy(), f.copy()
    v.setflags(write=False)
    f.setflags(write=False)
    normal = SurfaceCycleTopology(v, f)
    mirrored = SurfaceCycleTopology(v * [-3, 2, 1], f[:, ::-1])
    assert len(normal.get_shortest_noncontractible_cycle()) == len(mirrored.get_shortest_noncontractible_cycle())
    np.testing.assert_array_equal(v, original_v)
    np.testing.assert_array_equal(f, original_f)


def test_bad_meshes():
    v, f = sphere()
    with pytest.raises(ValueError, match="closed"):
        SurfaceCycleTopology(v, f[:-1])
    with pytest.raises(ValueError, match="Isolated"):
        SurfaceCycleTopology(np.vstack((v, [8, 8, 8])), f)
    with pytest.raises(ValueError, match="connected"):
        SurfaceCycleTopology(np.vstack((v, v+3)), np.vstack((f, f+4)))
    bad = f.copy()
    bad[0] = bad[0, ::-1]
    with pytest.raises(ValueError, match="topology"):
        SurfaceCycleTopology(v, bad)
    with pytest.raises(ValueError, match="Degenerate"):
        SurfaceCycleTopology(v * [1, 1, 0], f)
    with pytest.raises(ValueError, match="nonempty"):
        SurfaceCycleTopology(v, np.empty((0, 3), dtype=int))


def test_nonmanifold_pinched_vertex_rejected():
    v, f = sphere()
    pinched_v = np.vstack((v, -v[1:]))
    pinched_f = np.vstack((f, np.where(f == 0, 0, f + 3)))
    with pytest.raises(ValueError):
        SurfaceCycleTopology(pinched_v, pinched_f)


@pytest.mark.parametrize("ids", [[], [0, 1, 2], [[0]], [0., 1., 0.], [-1], [2**63], [0, 0], [50],
                                  [0, 17, 0]])
def test_bad_cycles(ids):
    with pytest.raises(ValueError):
        v, f = torus()
        SurfaceCycleTopology(v, f).is_contractible(ids)


@pytest.mark.parametrize("base", [-1, 50, True, 2.2])
def test_bad_base(base):
    v, f = torus()
    with pytest.raises((TypeError, ValueError)):
        SurfaceCycleTopology(v, f).get_shortest_noncontractible_cycle(base_vertex=base)
