"""精确球面核对象、空间圆/弧交集和基于参考球的 θ 参数谓词。"""
from sindre_cgal import _spherical_kernel_modes as _native

SphericalPoint3 = _native.SphericalPoint3
Sphere3 = _native.Sphere3
Plane3 = _native.Plane3
Circle3 = _native.Circle3
CircularArc3 = _native.CircularArc3


def intersect(first, second, third=None):
    """返回带类型及重数的原生精确几何，不把重合结果转为离散点。"""
    if third is None:
        modes = (
            (Circle3, Circle3, _native.meet_circles),
            (Circle3, Plane3, _native.meet_circle_plane),
            (Circle3, Sphere3, _native.meet_circle_sphere),
            (CircularArc3, CircularArc3, _native.meet_arcs),
            (CircularArc3, Plane3, _native.meet_arc_plane),
        )
        for a, b, native in modes:
            if isinstance(first, a) and isinstance(second, b):
                return native(first, second)
            if isinstance(second, a) and isinstance(first, b):
                return native(second, first)
    else:
        values = first, second, third
        spheres = [p for p in values if isinstance(p, Sphere3)]
        planes = [p for p in values if isinstance(p, Plane3)]
        if len(spheres) + len(planes) == 3 and spheres:
            return (
                _native.meet_sphere_planes if len(spheres) == 1 else
                _native.meet_spheres_plane if len(spheres) == 2 else
                _native.meet_spheres
            )(*spheres, *planes)
    raise ValueError("Unsupported group of exact spherical objects")


def get_circle_type(circle, sphere):
    """返回 normal、threaded、polar、bipolar 原生分类。"""
    return ("normal", "threaded", "polar", "bipolar")[circle.classify(sphere)]


def compare_theta(first, second, sphere):
    """原生经度比较，不接受极点或偏离参考球的点。"""
    return _native.compare_theta(first, second, sphere)


def compare_z_at_theta(point, arc, sphere):
    """给定有效经度时比较点和 θ 单调弧的 z 高度。"""
    return _native.compare_z_at_theta(point, arc, sphere)


def compare_z_to_right(first, second, point, sphere, *, left=False):
    """在共用精确点的左或右经度一侧比较两条 θ 单调弧。"""
    return _native.compare_z_to_right(first, second, point, sphere, bool(left))
