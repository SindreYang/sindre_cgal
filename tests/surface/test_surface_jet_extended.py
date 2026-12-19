"""CGAL 原生一阶和高阶 Jet；PCA 输出的量纲与直观谱一致。"""
import numpy as np
import pytest

from sindre_cgal.surface_differentials import fit_surface_jet


def sample_plane():
    x,y=np.meshgrid(np.linspace(-1.,1.,9),np.linspace(-.7,.7,9))
    p=np.column_stack((x.ravel(),y.ravel(),.2*x.ravel()-.37*y.ravel()+.4))
    return np.vstack(([0.,0.,.4],p[np.any(p!=[0,0,.4],axis=1)]))


@pytest.mark.parametrize("degree", [1,2])
def test_first_order_monge_has_tangent_frame_not_curvatures(degree):
    p=sample_plane()
    expected=np.array([.2,-.37,-1.])
    expected/=np.linalg.norm(expected)
    origin,frame,coefficients,condition=fit_surface_jet(p,expected,degree=degree,order=1)
    np.testing.assert_allclose(origin,p[0],atol=1e-12)
    np.testing.assert_allclose(frame[2],expected,atol=1e-12)
    np.testing.assert_allclose(frame@frame.T,np.eye(3),atol=1e-12)
    assert np.linalg.det(frame)>0.99
    assert coefficients.shape==(0,) and np.isfinite(condition)


@pytest.mark.parametrize("degree", [5,6])
def test_high_fit_degree_distinct_from_monge_order(degree):
    x, y = np.meshgrid(np.arange(-5., 6.) / 4, np.arange(-5., 6.) / 8)
    x, y = x.ravel(), y.ravel()
    # 保持 PCA 原生拟合架与切平面同轴。五次项与 x 的离散内积为零，
    # 但在原点有非零三阶导数；六次项有同样可解析的二、四阶导数。
    mean_y2 = np.mean(y*y)
    perturbation = .02*x**3*(y*y-mean_y2) if degree == 5 else .02*x**6
    z = .2*x*x + .08*y*y + perturbation
    lattice = np.column_stack((x, y, z))
    p = np.vstack(([0., 0., 0.], lattice[(x != 0) | (y != 0)]))
    origin, frame, coeff, condition = fit_surface_jet(p, [0, 0, 1], degree=degree, order=4)
    assert len(coeff) == 11 and np.isfinite(condition)
    np.testing.assert_allclose(origin, [0, 0, 0], atol=1e-10)
    np.testing.assert_allclose(frame[2], [0, 0, 1], atol=1e-10)
    np.testing.assert_allclose(coeff[:2], [.4, .16], atol=1e-8)
    expected_dx3 = -6 * .02 * mean_y2 if degree == 5 else 0.
    assert coeff[2] * frame[0, 0] == pytest.approx(expected_dx3, abs=1e-8)
    np.testing.assert_allclose(coeff[6:], 0., atol=1e-8)


def test_jet_on_asymmetric_world_axes_approaches_analytic_curvatures():
    x, y = np.meshgrid(np.linspace(-.9, 1, 11), np.linspace(-.8, .95, 11))
    x, y = x.ravel(), y.ravel()
    p = np.vstack(([0., 0., 0.], np.column_stack((x, y, .2*x*x + .08*y*y + .02*x**5))))
    expected = np.asarray([.4, .16])
    # 倾斜的原生 PCA 坐标系中不再是有限五次的高度函数。
    errors = [
        np.linalg.norm(fit_surface_jet(p, [0, 0, 1], degree=d, order=4)[2][:2] - expected)
        for d in (5, 6)
    ]
    assert errors[1] < errors[0] < .001


def test_native_pca_diagnostics_in_original_units():
    points=5*sample_plane()+15
    *_,values,basis=fit_surface_jet(points,[0,0,1],return_pca=True)
    cov=np.cov(points,rowvar=False,bias=True)
    expected=np.linalg.eigvalsh(cov)[::-1]
    np.testing.assert_allclose(values,expected,atol=1e-12)
    np.testing.assert_allclose(basis@basis.T,np.eye(3),atol=1e-12)
    np.testing.assert_allclose(basis@cov@basis.T,np.diag(values),atol=1e-12)
