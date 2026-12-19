import pytest
import numpy as np

from compas.geometry import Box, Sphere
from compas.datastructures import Mesh

from sindre_cgal.booleans import (
    boolean_chain,
    boolean_chain_with_face_source,
    boolean_difference_mesh_mesh,
    boolean_difference_mesh_mesh_with_edges,
    boolean_difference_mesh_mesh_with_face_source,
    boolean_difference_mesh_meshes,
    boolean_intersection_mesh_mesh,
    boolean_intersection_mesh_mesh_with_edges,
    boolean_intersection_mesh_mesh_with_face_source,
    boolean_union_mesh_mesh,
    boolean_union_mesh_mesh_with_edges,
    boolean_union_mesh_mesh_with_face_source,
    split_mesh_mesh,
)


@pytest.fixture
def box_sphere_meshes():
    """Create test box and sphere meshes."""
    box = Box.from_width_height_depth(2.0, 2.0, 2.0)
    sphere = Sphere(1.0, point=[1, 1, 1])

    box_mesh = box.to_vertices_and_faces(triangulated=True)
    sphere_mesh = sphere.to_vertices_and_faces(u=32, v=32, triangulated=True)

    return box_mesh, sphere_mesh


def test_boolean_union(box_sphere_meshes):
    """Test boolean union operation."""
    mesh_a, mesh_b = box_sphere_meshes
    vertices, faces = boolean_union_mesh_mesh(mesh_a, mesh_b)

    assert isinstance(vertices, np.ndarray)
    assert isinstance(faces, np.ndarray)
    assert vertices.shape[1] == 3  # 3D points
    assert faces.shape[1] == 3  # Triangle faces
    assert len(vertices) > 0
    assert len(faces) > 0

    # Create mesh to verify topology
    mesh = Mesh.from_vertices_and_faces(vertices, faces)
    assert mesh.is_valid()
    assert mesh.euler() == 2  # Valid closed manifold


def test_boolean_difference(box_sphere_meshes):
    """Test boolean difference operation."""
    mesh_a, mesh_b = box_sphere_meshes
    vertices, faces = boolean_difference_mesh_mesh(mesh_a, mesh_b)

    assert isinstance(vertices, np.ndarray)
    assert isinstance(faces, np.ndarray)
    assert vertices.shape[1] == 3
    assert faces.shape[1] == 3
    assert len(vertices) > 0
    assert len(faces) > 0

    # Create mesh to verify topology
    mesh = Mesh.from_vertices_and_faces(vertices, faces)
    assert mesh.is_valid()
    assert mesh.euler() == 2  # Valid closed manifold


def test_boolean_intersection(box_sphere_meshes):
    """Test boolean intersection operation."""
    mesh_a, mesh_b = box_sphere_meshes
    vertices, faces = boolean_intersection_mesh_mesh(mesh_a, mesh_b)

    assert isinstance(vertices, np.ndarray)
    assert isinstance(faces, np.ndarray)
    assert vertices.shape[1] == 3
    assert faces.shape[1] == 3
    assert len(vertices) > 0
    assert len(faces) > 0

    # Create mesh to verify topology
    mesh = Mesh.from_vertices_and_faces(vertices, faces)
    assert mesh.is_valid()
    assert mesh.euler() == 2  # Valid closed manifold


def test_split(box_sphere_meshes):
    """Test mesh split operation."""
    mesh_a, mesh_b = box_sphere_meshes
    vertices, faces = split_mesh_mesh(mesh_a, mesh_b)

    assert isinstance(vertices, np.ndarray)
    assert isinstance(faces, np.ndarray)
    assert vertices.shape[1] == 3
    assert faces.shape[1] == 3
    assert len(vertices) > 0
    assert len(faces) > 0

    # Create mesh to verify components
    mesh = Mesh.from_vertices_and_faces(vertices, faces)
    assert mesh.is_valid()

    # Split should create at least 2 connected vertex groups
    components = list(mesh.connected_vertices())
    print(components)
    assert len(components) >= 2


@pytest.mark.parametrize(
    "fn",
    [
        boolean_union_mesh_mesh_with_edges,
        boolean_difference_mesh_mesh_with_edges,
        boolean_intersection_mesh_mesh_with_edges,
    ],
)
def test_boolean_with_edges(box_sphere_meshes, fn):
    """Edge-tracking variants return (V, F, E) with valid intersection edges."""
    mesh_a, mesh_b = box_sphere_meshes
    V, F, E = fn(mesh_a, mesh_b)

    assert V.shape[1] == 3 and F.shape[1] == 3 and E.shape[1] == 2
    assert len(V) > 0 and len(F) > 0 and len(E) > 0
    # All edge indices must reference valid vertices in V.
    assert E.min() >= 0
    assert E.max() < len(V)


def test_boolean_difference_mesh_meshes(box_sphere_meshes):
    """Consolidate-then-subtract returns the same shape as a single difference."""
    box, sphere = box_sphere_meshes

    V_single, F_single = boolean_difference_mesh_mesh(box, sphere)
    V_multi, F_multi = boolean_difference_mesh_meshes(box, [sphere])

    # Single-cutter case must match the single-mesh API.
    assert V_multi.shape == V_single.shape
    assert F_multi.shape == F_single.shape

    # With a second cutter at the opposite corner, the result has more cuts.
    sphere_b = (np.asarray(sphere[0]) - np.array([2.0, 2.0, 2.0]), np.asarray(sphere[1]))
    V_two, F_two = boolean_difference_mesh_meshes(box, [sphere, sphere_b])
    assert len(V_two) > len(V_single)


@pytest.mark.parametrize(
    "fn",
    [
        boolean_union_mesh_mesh_with_face_source,
        boolean_difference_mesh_mesh_with_face_source,
        boolean_intersection_mesh_mesh_with_face_source,
    ],
)
def test_boolean_with_face_source(box_sphere_meshes, fn):
    """Face-source variants tag every output face with [mesh_id, face_id]."""
    A, B = box_sphere_meshes
    V, F, S = fn(A, B)

    assert S.shape == (F.shape[0], 2)
    mesh_ids, face_ids = S[:, 0], S[:, 1]

    # Every output face is tagged.
    assert (mesh_ids != -1).all()
    # mesh_id is 0 (A) or 1 (B); face_id is within that mesh's range.
    n_a, n_b = len(A[1]), len(B[1])
    assert ((mesh_ids != 0) | ((face_ids >= 0) & (face_ids < n_a))).all()
    assert ((mesh_ids != 1) | ((face_ids >= 0) & (face_ids < n_b))).all()
    # Both inputs contribute when the operands overlap.
    assert (mesh_ids == 0).any()
    assert (mesh_ids == 1).any()


def test_boolean_chain_single_step(box_sphere_meshes):
    """A single-step chain produces a valid closed manifold of the same kind
    as the dedicated single-call API. The exact vertex/face counts may differ
    because boolean_chain runs autorefine + snap rounding on the result, which
    folds near-coincident vertices."""
    from compas.datastructures import Mesh as ComMesh

    A, B = box_sphere_meshes
    V, F = boolean_chain([A, B], ["difference"])
    assert V.shape[1] == 3 and F.shape[1] == 3
    assert V.shape[0] > 0 and F.shape[0] > 0
    mesh = ComMesh.from_vertices_and_faces(V, F)
    assert mesh.is_valid()
    assert mesh.euler() == 2


def test_boolean_chain_xor_self_is_empty(box_sphere_meshes):
    """A xor A = empty mesh."""
    A, _ = box_sphere_meshes
    V, F = boolean_chain([A, A], ["xor"])
    assert V.shape == (0, 3) and F.shape == (0, 3)


def test_boolean_chain_validation(box_sphere_meshes):
    A, B = box_sphere_meshes
    with pytest.raises(ValueError):
        boolean_chain([A, B], ["nope"])  # unknown op
    with pytest.raises(ValueError):
        boolean_chain([A, B, A], ["difference"])  # mismatched lengths


def test_boolean_chain_with_face_source():
    """Three-mesh chain: cube - sphere - cylinder. Every output face must be
    tagged with one of {0, 1, 2}."""
    from compas.geometry import Box, Cylinder, Frame, Sphere

    cube = Box(2).to_vertices_and_faces(triangulated=True)
    sphere = Sphere(0.8, point=[1, 1, 1]).to_vertices_and_faces(u=32, v=32, triangulated=True)
    cyl = Cylinder(0.4, 4.0, Frame([0, 0, 0], [1, 0, 0], [0, 1, 0])).to_vertices_and_faces(u=32, triangulated=True)

    V, F, S = boolean_chain_with_face_source(
        [cube, sphere, cyl],
        ["difference", "difference"],
    )
    assert S.shape == (F.shape[0], 2)
    mids = S[:, 0]
    assert (mids != -1).all()
    # All three input meshes contribute (each survives in some part of the result).
    assert (mids == 0).any()
    assert (mids == 1).any()
    assert (mids == 2).any()


def test_boolean_chain_with_face_source_xor_rejected(box_sphere_meshes):
    A, B = box_sphere_meshes
    with pytest.raises(ValueError):
        boolean_chain_with_face_source([A, B], ["xor"])


def test_boolean_chain_drilled_rounded_cube():
    """Reproduces the example_boolean_difference_mesh_meshes.py CSG case
    that previously crashed with "Non-handled triple intersection" — now
    runs end-to-end thanks to autorefine_triangle_soup + snap rounding."""
    from compas.geometry import Box, Cylinder, Frame, Sphere

    cube = Box(2).to_vertices_and_faces(triangulated=True)
    sphere = Sphere(1.3, point=[0, 0, 0]).to_vertices_and_faces(u=64, v=64, triangulated=True)

    def cyl(axis, r=0.6):
        if axis == "x":
            frame = Frame([0, 0, 0], [0, 1, 0], [0, 0, 1])
        elif axis == "y":
            frame = Frame([0, 0, 0], [0, 0, 1], [1, 0, 0])
        else:
            frame = Frame([0, 0, 0], [1, 0, 0], [0, 1, 0])
        return Cylinder(r, 4.0, frame).to_vertices_and_faces(u=48, triangulated=True)

    V, F = boolean_chain(
        [cube, sphere, cyl("x"), cyl("y"), cyl("z")],
        ["intersection", "difference", "difference", "difference"],
    )
    assert V.shape[0] > 0
    assert F.shape[0] > 0
    assert F.shape[1] == 3


def test_boolean_with_face_source_disjoint(box_sphere_meshes):
    """When B is far away, A - B equals A and every face came from A."""
    box, sphere = box_sphere_meshes
    far_sphere = (np.asarray(sphere[0]) + np.array([100.0, 100.0, 100.0]), np.asarray(sphere[1]))

    V, F, S = boolean_difference_mesh_mesh_with_face_source(box, far_sphere)
    assert (S[:, 0] == 0).all()
    # face_ids should be a permutation of [0, n_a) since no faces were cut.
    assert sorted(S[:, 1].tolist()) == list(range(len(box[1])))


@pytest.mark.parametrize(
    ("union", "intersection"),
    [
        (boolean_union_mesh_mesh, boolean_intersection_mesh_mesh),
        (boolean_union_mesh_mesh_with_edges, boolean_intersection_mesh_mesh_with_edges),
        (boolean_union_mesh_mesh_with_face_source, boolean_intersection_mesh_mesh_with_face_source),
    ],
)
def test_edge_touching_union_is_not_an_empty_result(union, intersection):
    """沿一条边相接的两个实心立方体：并集非流形，零体积交集合法。"""
    v, f = Box.from_width_height_depth(2, 2, 2).to_vertices_and_faces(triangulated=True)
    v, f = np.asarray(v), np.asarray(f, dtype=np.int32)
    a, b = (v, f), (v + [2, 2, 0], f)
    with pytest.raises(RuntimeError, match="[Mm]anifold"):
        union(a, b)
    vertices, faces, *_ = intersection(a, b)
    assert vertices.shape == faces.shape == (0, 3)


def test_corefine_crossing_open_surfaces():
    from sindre_cgal.booleans import corefine_meshes

    va = np.array([[-2., -2., 0.], [2., -2., 0.], [0., 2., 0.]])
    vb = np.array([[0., -1., -1.], [0., 1., -1.], [0., 0., 1.]])
    faces = np.array([[0, 1, 2]], dtype=np.int32)
    a_copy, b_copy = va.copy(), vb.copy()
    a, b = corefine_meshes((va, faces), (vb, faces))

    def seam_and_normals(mesh):
        v, f = mesh
        triangles = v[f]
        normals = np.cross(triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0])
        seam = {tuple(sorted((float(p[1]), float(q[1]))))
                for tri in triangles for p, q in zip(tri, np.roll(tri, -1, axis=0))
                if np.allclose(p[[0, 2]], 0.) and np.allclose(q[[0, 2]], 0.)}
        return seam, normals

    # The support planes meet along the entire y-axis, but the two input
    # triangles overlap on that line only for -0.5 <= y <= 0.5.
    expected_seam = {(-0.5, 0.5)}
    axis_edges = []
    for result, normal in ((a, [0., 0., 16.]), (b, [4., 0., 0.])):
        seam, normals = seam_and_normals(result)
        assert len(result[1]) > 1
        # A triangulation may also contain collinear edges outside the overlap.
        assert {edge for edge in seam if edge[0] < 0.5 and edge[1] > -0.5} == expected_seam
        axis_edges.append(seam)
        assert np.all(normals @ normal > 0)
        np.testing.assert_allclose(normals.sum(axis=0), normal)
    assert axis_edges[0] & axis_edges[1] == expected_seam
    np.testing.assert_array_equal(va, a_copy)
    np.testing.assert_array_equal(vb, b_copy)
    np.testing.assert_array_equal(faces, [[0, 1, 2]])


def test_corefine_disjoint_and_invalid_arrays():
    from sindre_cgal.booleans import corefine_meshes

    v = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
    f = np.array([[0, 1, 2]], dtype=np.int32)
    a, b = corefine_meshes((v, f), (v + [0., 0., 1.], f))
    assert len(a[1]) == len(b[1]) == 1
    np.testing.assert_array_equal(a[0], v)
    np.testing.assert_array_equal(b[0], v + [0., 0., 1.])
    with pytest.raises(ValueError):
        corefine_meshes((v, np.array([[0, 1, 3]])), (v, f))
    with pytest.raises(ValueError, match="nonempty"):
        corefine_meshes((v, np.empty((0, 3), dtype=np.int32)), (v, f))


def _mesh_volume(mesh):
    vertices, faces = mesh
    t = vertices[faces]
    return np.einsum("ij,ij->i", t[:, 0], np.cross(t[:, 1], t[:, 2])).sum() / 6


def test_boolean_multi_coplanar_containment():
    """同一调用含空结果及未请求位置，且不改输入数组。"""
    from sindre_cgal.booleans import boolean_mesh_mesh_multi

    v, f = Box.from_width_height_depth(4, 4, 4).to_vertices_and_faces(triangulated=True)
    v, f = np.asarray(v), np.asarray(f, dtype=np.int32)
    a, b = (v + [2, 2, 2], f.copy()), (v / 2 + [2, 2, 3], f.copy())
    before = [(x.copy(), y.copy()) for x, y in (a, b)]
    result = boolean_mesh_mesh_multi(a, b, operations=("intersection", "union", "reverse_difference"))
    assert list(result) == ["intersection", "union", "reverse_difference"]
    assert _mesh_volume(result["union"]) == pytest.approx(64)
    assert _mesh_volume(result["intersection"]) == pytest.approx(8)
    assert all(x.shape == (0, 3) for x in result["reverse_difference"])
    assert _mesh_volume(boolean_mesh_mesh_multi(a, b, operations=["difference"])["difference"]) == pytest.approx(56)
    for (v1, f1), (v2, f2) in zip((a, b), before):
        np.testing.assert_array_equal(v1, v2)
        np.testing.assert_array_equal(f1, f2)


def test_boolean_multi_native_failure_is_distinct():
    """沿一条边相接时，非流形并集不等于合法空交集。"""
    from sindre_cgal.booleans import boolean_mesh_mesh_multi

    v, f = Box.from_width_height_depth(2, 2, 2).to_vertices_and_faces(triangulated=True)
    v, f = np.asarray(v), np.asarray(f, dtype=np.int32)
    r = boolean_mesh_mesh_multi((v, f), (v + [2, 2, 0], f), operations=("union", "intersection"))
    assert r["union"] is None
    assert all(x.shape == (0, 3) for x in r["intersection"])
    assert "difference" not in r


@pytest.mark.parametrize("operations", ["union", (), ("xor",), ("union", "union"), ([],)])
def test_boolean_multi_invalid_requests(operations, box_sphere_meshes):
    from sindre_cgal.booleans import boolean_mesh_mesh_multi

    with pytest.raises(ValueError):
        boolean_mesh_mesh_multi(*box_sphere_meshes, operations=operations)


def test_boolean_multi_requires_closed_oriented_inputs(box_sphere_meshes):
    from sindre_cgal.booleans import boolean_mesh_mesh_multi

    (v, f), b = box_sphere_meshes
    for bad_f in (f[:-1], np.asarray(f)[:, ::-1], np.empty((0, 3), dtype=np.int32)):
        with pytest.raises(ValueError):
            boolean_mesh_mesh_multi((v, bad_f), b, operations=["union"])
