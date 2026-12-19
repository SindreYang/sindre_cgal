from fractions import Fraction

import numpy as np
import pytest

from sindre_cgal import hyperbolic_disk as disk
from sindre_cgal import hyperbolic_surface as surface
from sindre_cgal.bolza_triangulation import BolzaDelaunay2D


@pytest.mark.parametrize("traits", ["circular", "exact_sqrt"])
def test_native_disk_geodesic_traits_and_persistent_topology(traits):
    p = np.array([[0.,0.],[.25,0.],[0.,.25]])
    t = disk.HyperbolicDelaunay2(p, traits=traits)
    assert t.is_valid()
    assert t.locate([0.,0.])["site_ids"].tolist() == [0]
    assert t.locate([.04,.04])["kind"] == "face"
    assert len(t.get_topology()["faces"]) == 1
    assert np.linalg.norm(t.get_dual_vertex(0)) < 1.
    edge = t.get_dual_edge(0)
    assert edge["kind"] in ("diameter", "circle", "point")
    assert np.all(np.linalg.norm(edge["endpoints"], axis=1) <= 1. + 1e-12)
    assert t.insert([[.25,0.],[.10,.10]]).tolist() == [1,3]
    t.remove([3])
    assert t.insert([[.10,.10]]).tolist() == [4]
    assert t.is_valid() and set(t.get_topology()["site_ids"]) == {0,1,2,4}
    assert disk.get_geodesic([0.,0.],[.25,0.],traits=traits)["kind"] == "diameter"
    arc = disk.get_geodesic([.25,0.],[0.,.25],traits=traits)
    assert arc["kind"] == "circle"
    np.testing.assert_allclose(np.sum(arc["center"]**2), 1+arc["radius_squared"])
    assert len(disk.get_geodesic_triangle(p,traits=traits)) == 3
    with pytest.raises(ValueError, match="inside"):
        t.insert([[1.,0.]])
    with pytest.raises(ValueError, match="unknown|Unknown"):
        t.remove([3])


def test_genus2_centered_lift_and_exact_isometry_contract():
    domain = surface.generate_genus2_hyperbolic_domain(9)
    assert surface.is_valid_genus2_hyperbolic_domain(domain)
    chart = surface.triangulate_genus2_hyperbolic_domain(domain)
    centered = surface.triangulate_genus2_hyperbolic_domain(domain,centered=True)
    assert np.linalg.norm(chart.lifted_faces-centered.lifted_faces) > 1e-5
    def lengths(p):
        q = np.roll(p,-1,axis=1)
        return np.sort((np.sum((p-q)**2,axis=-1)/((1-np.sum(p*p,axis=-1))*(1-np.sum(q*q,axis=-1)))).ravel())
    np.testing.assert_allclose(lengths(chart.lifted_faces), lengths(centered.lifted_faces), rtol=1e-11,atol=1e-12)
    p = (Fraction(1,5),Fraction(1,7))
    first = surface.HyperbolicIsometry2.translation(p)
    other = surface.HyperbolicIsometry2.rotation((Fraction(1,4),Fraction(1,4)))
    assert first.apply(p) == (0,0)
    assert first.compose(other).apply(p) == first.apply(other.apply(p))
    assert surface.HyperbolicIsometry2.translation(p,inverse=True).compose(first).apply(p) == p


def test_bolza_queries_are_on_preserved_periodic_topology():
    angles = np.pi/4*np.arange(8)
    rows = np.c_[.6*np.cos(angles),.6*np.sin(angles)]
    t = BolzaDelaunay2D(rows)
    assert t.is_valid()
    snapshot = t.get_topology()
    at = t.locate(rows[0])
    assert at["kind"] == "vertex" and at["site_ids"].tolist() == [int(snapshot.input_vertices[0])]
    conflict = t.get_conflicts([.15,.13])
    assert len(conflict) and np.all((conflict>=0)&(conflict<len(snapshot.faces)))
    offsets = np.linalg.norm(snapshot.lifted_faces - snapshot.vertices[snapshot.faces],axis=-1)
    face = int(np.argmax(offsets.max(axis=1)))
    assert offsets[face].max()>.1
    center = t.get_dual_face(face)
    assert np.linalg.norm(center)<1
    for side in range(3):
        edge = t.get_dual_edge(face,side)
        assert any(np.allclose(x,center,atol=1e-12) for x in edge["endpoints"])
        assert np.all(np.linalg.norm(edge["endpoints"],axis=1)<1)
        if edge["kind"]=="circle":
            c,r = edge["center"],edge["radius_squared"]
            np.testing.assert_allclose(c @ c,1. + r,rtol=1e-11)
    with pytest.raises(ValueError,match="octagon"):
        t.locate([.98,0.])


@pytest.mark.parametrize("traits", ["circular", "exact_sqrt"])
def test_disk_locate_uses_finite_geodesic_edges(traits):
    state = disk.HyperbolicDelaunay2([[-.375, 0.], [.375, 0.], [0., .375]], traits=traits)
    edge = state.locate([0., 0.])
    assert edge["kind"] == "edge"
    assert set(edge["site_ids"]) == {0, 1}
    np.testing.assert_array_equal(state.locate([.375, 0.])["site_ids"], [1])
    assert state.locate([0., .125])["kind"] == "face"
    assert state.locate([.625, 0.])["kind"] == "outside_hull"
