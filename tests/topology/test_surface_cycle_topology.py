"""闭曲面边环的可收缩性、最短边数与拓扑约束回归。"""

import numpy as np
import pytest

from sindre_cgal.surface_cycle_topology import SurfaceCycleTopology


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


def _edges(faces):
    return {tuple(sorted((int(a), int(b)))) for face in faces for a, b in zip(face, np.roll(face, 1))}


@pytest.mark.parametrize("base", [None, 0, 19])
def test_native_weighted_euclidean_cycle_reports_actual_mesh_length(base):
    v, f = torus()
    top = SurfaceCycleTopology(v, f)
    cycle, cost = top.get_shortest_noncontractible_cycle(base_vertex=base, weights="euclidean", return_cost=True)
    assert_edge_cycle(f, cycle)
    assert not top.is_contractible(cycle)
    assert cost == pytest.approx(np.linalg.norm(np.diff(v[cycle], axis=0), axis=1).sum())
    if base is not None:
        assert cycle[0] == base


@pytest.mark.parametrize("base", [None, 0])
def test_custom_weights_change_global_and_based_native_cycle(base):
    m, n = 8, 6
    v, f = torus(m, n)
    seam = np.r_[np.arange(0, len(v), n), 0]
    cheap = {tuple(sorted((a, b))) for a, b in zip(seam[:-1], seam[1:])}
    weights = {edge: (1. if edge in cheap else 100.) for edge in _edges(f)}
    top = SurfaceCycleTopology(v, f)
    cycle, cost = top.get_shortest_noncontractible_cycle(base_vertex=base, weights=weights, return_cost=True)
    assert len(cycle) == m+1 and cost == m
    assert set(cycle) == set(seam)
    assert not top.is_contractible(cycle)
    if base is not None:
        assert cycle[0] == base
    assert len(top.get_shortest_noncontractible_cycle()) == n+1


def test_missing_or_duplicate_custom_edge_weights_are_rejected():
    v, f = torus()
    top = SurfaceCycleTopology(v, f)
    edges = sorted(_edges(f))
    with pytest.raises(ValueError, match="exactly one"):
        top.get_shortest_noncontractible_cycle(weights={edges[0]: 1.})
    weights = dict.fromkeys(edges[:-1], 1.)
    a, b = edges[0]
    weights[b, a] = 2.
    with pytest.raises(ValueError, match="unique"):
        top.get_shortest_noncontractible_cycle(weights=weights)


def test_face_width_incidence_rows_and_sphere_without_result():
    assert SurfaceCycleTopology(*sphere()).get_face_width_cycle().shape == (0, 2)
    v, f = torus()
    width = SurfaceCycleTopology(v, f).get_face_width_cycle()
    assert width.shape[0] >= 3 and width.shape[1] == 2
    for (a, fi), (b, _) in zip(width, np.roll(width, -1, axis=0)):
        assert a in f[fi] and b in f[fi]


def test_native_free_and_fixed_path_homotopy_are_distinct():
    v, f = torus()
    top = SurfaceCycleTopology(v, f)
    alpha = np.r_[np.arange(6), 0]
    moved = alpha + 6
    assert top.are_freely_homotopic(alpha, moved)
    assert not top.are_freely_homotopic(alpha, alpha[::-1])
    assert not top.are_homotopic_with_fixed_endpoints(alpha, moved)
    a, b, c = f[0]
    assert top.are_homotopic_with_fixed_endpoints([a, c], [a, b, c])
    assert top.are_homotopic_with_fixed_endpoints([a], [a, b, a])
    with pytest.raises(ValueError, match="two closed"):
        top.are_freely_homotopic([a, c], [a, b, c])


def test_native_path_is_simple_differs_from_homotopy_to_simple():
    top = SurfaceCycleTopology(*torus())
    meridian = [0, 1, 2, 3, 4, 5, 0]
    backtracking = top.make_path([0, 1, *meridian])
    assert not backtracking.is_simple()
    assert top.is_homotopic_to_simple_cycle(backtracking)
    twice = top.make_path(meridian + meridian[1:])
    assert not top.is_homotopic_to_simple_cycle(twice)
    assert top.make_path(meridian).is_simple()


def test_native_editable_path_owns_surface_and_tracks_endpoints():
    v, f = torus()
    top = SurfaceCycleTopology(v, f)
    p, q = top.make_path([0, 1]), top.make_path([1, 2, 3])
    p.extend(q)
    np.testing.assert_array_equal(p.get_vertices(), [0, 1, 2, 3])
    q.reverse()
    np.testing.assert_array_equal(q.get_vertices(), [3, 2, 1])
    with pytest.raises(ValueError, match="different surface"):
        SurfaceCycleTopology(v, f).is_contractible(p)
    with pytest.raises(ValueError, match="endpoints"):
        q.extend(p)
    del top
    p.reverse()
    p.append(5)
    np.testing.assert_array_equal(p.get_vertices(), [3, 2, 1, 0, 5])
    p.clear()
    p.append(2)
    assert p.is_closed() and p.is_simple()


def _cylinder():
    n = 8
    t = np.arange(n) * (2*np.pi/n)
    low = np.column_stack([np.cos(t), np.sin(t), np.zeros(n)])
    faces = []
    for i in range(n):
        j = (i+1)%n
        faces.extend(([i, j, j+n], [i, j+n, i+n]))
    return (np.vstack((low, low + [0, 0, 1.])), np.array(faces)), n


def test_boundary_simple_paths_check_undirected_edge_and_open_last_vertex():
    args, n = _cylinder()
    top = SurfaceCycleTopology(*args, allow_boundary=True)
    assert top.make_path([]).is_simple()
    assert top.make_path([0]).is_simple()
    assert not top.make_path([0, 1, 0]).is_simple()
    loop = top.make_path([*range(n), 0])
    assert loop.is_simple()
    loop.reverse()
    assert loop.is_simple()
    # 每条边只走一次，但开路径的末点是已经经过的顶点。
    repeated_last = top.make_path([0, 1, 2, 2+n, 1+n, 1])
    assert not repeated_last.is_closed()
    assert not repeated_last.is_simple()


def test_open_cylinder_native_homotopy_does_not_cap_boundary():
    args, n = _cylinder()
    top = SurfaceCycleTopology(*args, allow_boundary=True)
    low = np.r_[np.arange(n), 0]
    assert not top.is_contractible(low)
    assert top.are_freely_homotopic(low, low+n)
    f = args[1]
    assert top.is_contractible(np.r_[f[1], f[1, 0]])
    with pytest.raises(ValueError, match="closed"):
        top.get_shortest_noncontractible_cycle()


def test_seeded_native_walk_and_closed_walk_steps_are_bounded():
    v, f = torus()
    top = SurfaceCycleTopology(v, f)
    rows = top.get_random_walk(30, seed=567)
    np.testing.assert_array_equal(rows, top.get_random_walk(30, seed=567))
    assert len(rows) == 31
    edge_set = _edges(f)
    assert all(tuple(sorted((a, b))) in edge_set for a, b in zip(rows[:-1], rows[1:]))
    ring = top.get_random_closed_walk(25, seed=567, max_steps=60_000)
    assert len(ring) >= 26
    assert_edge_cycle(f, ring)
    with pytest.raises(RuntimeError, match="did not close"):
        top.get_random_closed_walk(1, seed=3, max_steps=1)
