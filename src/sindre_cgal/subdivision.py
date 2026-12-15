import operator
from collections.abc import Sequence

import numpy as np

from sindre_cgal import _subdivision  # type: ignore
from sindre_cgal import _types_std  # noqa: F401 # type: ignore

from .types import VerticesFaces
from .types import VerticesFacesNumpy


def mesh_subdivide_catmull_clark(
    mesh: tuple[Sequence, Sequence[Sequence[int]] | np.ndarray], k=1, *, preserve_geometry: bool = False,
) -> tuple[np.ndarray, np.ndarray | list[list[int]]]:
    """Subdivide a mesh with the Catmull Clark scheme.

    Polygon face rows may have different lengths. Zero iterations return a
    copy without changing faces; ragged face rows are returned as lists.

    Parameters
    ----------
    mesh
        The mesh to remesh.
    k
        The number of subdivision steps.
    preserve_geometry
        Use CGAL's linear mask rather than smoothing. It keeps existing
        vertices and inserts edge midpoints and arithmetic face centers.
        This subdivides planar convex faces without changing their surface;
        concave or nonplanar faces have no such geometry guarantee.

    Returns
    -------
    VerticesFacesNumpy

    Examples
    --------
    >>> from compas.geometry import Box, Polyhedron
    >>> from sindre_cgal.subdivision import mesh_subdivide_catmull_clark

    >>> box = Box(1)
    >>> mesh = box.to_vertices_and_faces()

    >>> result = mesh_subdivide_catmull_clark(mesh, k=3)
    >>> shape = Polyhedron(*result)

    """
    V, F = mesh
    if not isinstance(preserve_geometry, (bool, np.bool_)):
        raise TypeError("preserve_geometry must be a boolean")
    V = np.asarray(V, dtype=np.float64, order="C")
    k = operator.index(k)
    if k < 0 or k > np.iinfo(np.uint32).max:
        raise ValueError("k must be a non-negative 32-bit iteration count")
    if V.ndim != 2 or V.shape[1] != 3 or not np.isfinite(V).all() or len(V) > np.iinfo(np.int32).max:
        raise ValueError("Expected finite Nx3 vertices with 32-bit indices")
    rings = []
    for face in F:
        indices = [operator.index(index) for index in face]
        if len(indices) < 3 or len(indices) != len(set(indices)):
            raise ValueError("Each face must contain at least three distinct vertices")
        if any(index < 0 or index >= len(V) for index in indices):
            raise ValueError("Face index out of range")
        rings.append(indices)
    if k == 0:
        if not rings or len({len(ring) for ring in rings}) == 1:
            width = len(rings[0]) if rings else (F.shape[1] if isinstance(F, np.ndarray) and F.ndim == 2 else 0)
            return V.copy(), np.asarray(rings, dtype=np.int32).reshape(len(rings), width)
        return V.copy(), rings
    native_faces = _types_std.VectorVectorInt()
    for ring in rings:
        native_faces.append(_types_std.VectorInt(ring))
    return _subdivision.subd_catmullclark(V, native_faces, k, bool(preserve_geometry))


def mesh_subdivide_loop(mesh: VerticesFaces, k=1, *, preserve_geometry: bool = False) -> VerticesFacesNumpy:
    """Subdivide a mesh with the Loop scheme.

    Parameters
    ----------
    mesh
        The mesh to remesh.
    k
        The number of subdivision steps.
    preserve_geometry
        Use the native linear mask to keep original vertices and split each
        triangle into four with edge midpoints, without Loop smoothing.

    Returns
    -------
    VerticesFacesNumpy

    """
    V, F = mesh
    V = np.asarray(V, dtype=np.float64, order="C")
    if not isinstance(preserve_geometry, (bool, np.bool_)):
        raise TypeError("preserve_geometry must be a boolean")
    if preserve_geometry:
        k = operator.index(k)
        if k < 0 or k > np.iinfo(np.uint32).max:
            raise ValueError("k must be a non-negative 32-bit iteration count")
        F = np.asarray(F)
        if F.ndim != 2 or F.shape[1] != 3 or F.dtype.kind not in "iu":
            raise ValueError("Expected Mx3 integer triangular faces")
        if F.size and (F.min() < 0 or F.max() >= len(V) or F.max() > np.iinfo(np.int32).max):
            raise ValueError("Face index out of range")
    F = np.asarray(F, dtype=np.int32, order="C")
    return _subdivision.subd_loop(V, F, k, bool(preserve_geometry))


def mesh_subdivide_sqrt3(mesh: VerticesFaces, k=1) -> VerticesFacesNumpy:
    """Subdivide a mesh with the Sqrt3 scheme.

    Parameters
    ----------
    mesh
        The mesh to remesh.
    k
        The number of subdivision steps.

    Returns
    -------
    VerticesFacesNumpy

    """
    V, F = mesh
    V = np.asarray(V, dtype=np.float64, order="C")
    F = np.asarray(F, dtype=np.int32, order="C")
    return _subdivision.subd_sqrt3(V, F, k)
