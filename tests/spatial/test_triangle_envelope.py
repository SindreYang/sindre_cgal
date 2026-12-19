import numpy as np
import pytest

from sindre_cgal.triangle_envelope import TriangleEnvelope3


def triangle(z):
    xy = np.array([[0., 0], [4., 0], [0., 4]])
    return np.c_[xy, z(xy[:, 0], xy[:, 1])]


def unpack(result):
    z, dims, offsets, sources = result
    return z, dims, [sources[a:b].tolist() for a, b in zip(offsets[:-1], offsets[1:])]


@pytest.mark.parametrize("upper", [False, True])
def test_crossing_triangles_query_extrema_and_ties(upper):
    a = triangle(lambda x, y: x)
    b = triangle(lambda x, y: 2-x)
    env = TriangleEnvelope3(np.vstack([a,b]), [[0, 1, 2], [5, 4, 3]], upper=upper)
    z, dims, refs = unpack(env.evaluate([[.5, .5], [1., 1.], [2., 1.], [1., 3.], [0., 0.], [5., 5.]]))
    expected = [1.5, 1., 2., 1., 2., np.nan] if upper else [.5, 1., 0., 1., 0., np.nan]
    single = [1, 0] if upper else [0, 1]
    np.testing.assert_allclose(z, expected)
    np.testing.assert_array_equal(dims, [2, 1, 2, 0, 0, -1])
    assert refs == [[single[0]], [0, 1], [single[1]], [0, 1], [single[0]], []]
    g = env.get_projected_geometry()
    assert any(np.all(edge == [1, 0]) for edge in (g.vertices[g.edges[:, :2]]).reshape(-1, 2))
    assert any(g.edge_sources[a:b].tolist()==[0, 1] for a,b in zip(g.edge_source_offsets[:-1],g.edge_source_offsets[1:]))


def test_coplanar_duplicate_faces_are_all_traced():
    v = triangle(lambda x, y: x+2*y)
    env = TriangleEnvelope3(v, [[0,1,2],[2,1,0],[1,2,0]])
    z, dims, refs = unpack(env.evaluate([[1, 1], [1, 0], [4, 0], [1, 4]]))
    np.testing.assert_allclose(z, [3., 1., 4., np.nan])
    np.testing.assert_array_equal(dims, [2, 1, 0, -1])
    assert refs == [[0,1,2], [0,1,2], [0,1,2], []]


def test_hole_retains_bounded_uncovered_face_and_oriented_edges():
    xy = np.array([[0,0],[6,0],[6,6],[0,6],[2,2],[4,2],[4,4],[2,4]])
    v = np.c_[xy, np.ones(len(xy))]
    f = []
    for i in range(4):
        j = (i+1)%4
        f += [[i,j,j+4],[i,j+4,i+4]]
    env = TriangleEnvelope3(v, f)
    z, dims, refs = unpack(env.evaluate([[3,3], [3,1], [3,2], [-1,-1]]))
    np.testing.assert_allclose(z, [np.nan,1,1,np.nan])
    assert refs[0] == refs[-1] == [] and dims[2] == 1
    projection = env.get_projected_geometry()
    empty = np.flatnonzero(np.diff(projection.face_source_offsets)==0)
    assert len(empty) == 2 and empty[0] == 0
    hole_edges = projection.edges[np.any(projection.edges[:,2:]==empty[1],axis=1)]
    assert len(hole_edges) == 4
    for a,b,left,right in hole_edges:
        p,q = projection.vertices[[a,b]]
        e=q-p
        towards_center = np.array([3.,3.])-p
        cross=e[0]*towards_center[1]-e[1]*towards_center[0]
        assert (left == empty[1]) == (cross > 0)
    assert np.isin(projection.face_sources, np.arange(8)).all()


def test_empty_mesh_and_queries():
    env = TriangleEnvelope3(np.empty((0,3)), np.empty((0,3),dtype=np.int32))
    z, dims, refs = unpack(env.evaluate([[0,0]]))
    assert np.isnan(z[0]) and dims.tolist() == [-1] and refs == [[]]
    assert env.evaluate(np.empty((0,2)))[0].shape == (0,)
    g = env.get_projected_geometry()
    assert g.edges.shape == (0,4) and g.vertices.shape == (0,2)
    assert g.face_source_offsets.tolist() == [0,0]


@pytest.mark.parametrize("vertices,indices", [
    ([[0,0,0],[1,0,1],[2,0,0]], [[0,1,2]]),
    ([[0,0,0],[1,0,1],[0,1,0]], [[0,1,1]]),
    ([[0,0,0],[1,0,1],[0,1,0]], [[0,1,-1]]),
    ([[0,0,0],[1,0,1],[0,1,0]], [[0,1,3]]),
    ([[0,0,0],[1,0,1],[0,1,0]], [[0,1,4294967296]]),
    ([[0,0,0],[1,0,1],[0,1,0]], [[0.,1.,2.]]),
    ([[0,0,0],[1,0,1],[0,1,np.inf]], [[0,1,2]]),
])
def test_invalid_input_is_not_silently_projected(vertices, indices):
    with pytest.raises(ValueError):
        TriangleEnvelope3(vertices, indices)


def test_random_queries_agree_with_brute_projected_interpolation():
    rng = np.random.default_rng(813)
    xy = rng.uniform(-3,3,(12,3,2))
    z = rng.uniform(-4,4,(12,3))
    v = np.concatenate([xy,z[...,None]],axis=2).reshape(-1,3)
    f = np.arange(len(v)).reshape(-1,3)
    q = rng.uniform(-3,3,(350,2))
    maps = np.linalg.inv((xy[:,1:]-xy[:,:1]).transpose(0,2,1))
    bc = np.einsum('sij,qsj->qsi',maps,q[:,None,:]-xy[:,0])
    bc = np.concatenate([1-bc.sum(axis=2,keepdims=True),bc],axis=2)
    inside = (bc>=0).all(axis=2)
    height = np.einsum('qsi,si->qs',bc,z)
    for upper in (False, True):
        env = TriangleEnvelope3(v,f,upper=upper)
        h, dims, owners = unpack(env.evaluate(q))
        k = np.where(inside,height,-np.inf if upper else np.inf)
        pick = k.argmax(1) if upper else k.argmin(1)
        np.testing.assert_allclose(h,np.where(inside.any(axis=1),k[np.arange(len(q)),pick],np.nan),atol=1e-12)
        assert all(x==([i] if active else []) for x,i,active in zip(owners,pick,inside.any(axis=1)))
        assert set(dims) <= {-1,2}


def test_point_only_contact_uses_both_original_face_ids():
    v = [[0,0,3],[2,0,3],[0,2,3],[0,0,3],[-2,0,3],[0,-2,3]]
    env = TriangleEnvelope3(v, [[0,1,2],[3,4,5]])
    z, dims, owners = unpack(env.evaluate([[0,0],[.5,.5],[-.5,-.5],[.5,-.5]]))
    np.testing.assert_allclose(z, [3,3,3,np.nan])
    np.testing.assert_array_equal(dims, [0,2,2,-1])
    assert owners == [[0,1],[0],[1],[]]


def test_projected_vertex_sources_preserve_input_rows_and_projection_order():
    v = [[0,0,3],[2,0,3],[0,2,3],[0,0,3],[-2,0,3],[0,-2,3]]
    env = TriangleEnvelope3(v, [[0,1,2],[3,4,5],[2,1,0]])
    projection = env.get_projected_geometry()
    assert len(projection) == 6
    offsets, ids = env.get_projected_vertex_sources()
    assert offsets.dtype == ids.dtype == np.int32
    rows = {tuple(p): ids[a:b].tolist()
            for p,a,b in zip(projection.vertices,offsets[:-1],offsets[1:])}
    assert rows == {
        (-2,0): [1], (0,-2): [1], (0,0): [0,1,2], (0,2): [0,2], (2,0): [0,2],
    }


def test_empty_projected_vertex_sources():
    env = TriangleEnvelope3(np.empty((0,3)), np.empty((0,3),dtype=np.int32))
    offsets, ids = env.get_projected_vertex_sources()
    np.testing.assert_array_equal(offsets, [0])
    assert ids.shape == (0,)
