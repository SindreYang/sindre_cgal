"""球面下/上包络分支、圆锥投影与源球面回溯。"""
import numpy as np
import pytest

from sindre_cgal.sphere_envelope import SphereEnvelope3


@pytest.mark.parametrize("upper", [False, True])
def test_sphere_envelope_retains_real_curved_boundary_and_ties(upper):
    env = SphereEnvelope3([[0, 0, 3, 2], [0, 0, 3, 2]], upper=upper)
    z, dim, off, ids = env.evaluate([[0, 0], [2, 0], [3, 0]])
    np.testing.assert_allclose(z, [5 if upper else 1, 3, np.nan])
    assert dim.tolist() == [2, 0, -1]
    assert off.tolist() == [0, 2, 4, 4]
    assert ids.tolist() == [0, 1, 0, 1]
    g = env.get_projected_geometry()
    assert len(g.edges) == 2
    assert g.degree.tolist() == [2, 2]
    assert sorted(g.root_branch.tolist()) == [-1, 1]
    assert g.face_offsets.tolist() == [0, 0, 2]
    for row in g.coefficients:
        np.testing.assert_allclose(row / row[0], [1, 1, 0, 0, 0, -4])


def test_upper_envelope_switches_source_with_distinct_overlapping_spheres():
    data = np.array([[-0.7, 0, 0, 2], [0.7, 0, 0.25, 1.8]])
    queries = np.array([[-1.25, 0], [1.25, 0], [0, 0], [0, 0.75]])
    heights = np.sqrt(data[None, :, 3]**2-np.sum((queries[:, None, :]-data[None, :, :2])**2, axis=2),
                      where=(np.sum((queries[:, None, :]-data[None, :, :2])**2, axis=2) <= data[None, :, 3]**2),
                      out=np.full((len(queries), 2), np.nan))
    for upper in (True, False):
        env = SphereEnvelope3(data, upper=upper)
        z, _, o, owners = env.evaluate(queries)
        per_sphere = data[None, :, 2] + (heights if upper else -heights)
        np.testing.assert_allclose(z, (np.nanmax if upper else np.nanmin)(per_sphere, axis=1))
        assert all(owners[a:b].tolist() == [i] for a,b,i in zip(o[:-1], o[1:],
                   (np.nanargmax if upper else np.nanargmin)(per_sphere, axis=1)))
    with pytest.raises(ValueError, match="radius"):
        SphereEnvelope3([[0, 0, 0, 0]])
