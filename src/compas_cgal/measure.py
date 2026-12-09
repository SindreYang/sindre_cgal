import numpy as np
from compas.plugins import plugin

from compas_cgal import _measure  # type: ignore
from compas_cgal import _types_std  # type: ignore

from .types import VerticesFaces


def mesh_area(mesh: VerticesFaces) -> float:
    """Compute the area of a triangle mesh.

    Parameters
    ----------
    mesh
        The mesh.

    Returns
    -------
    float
        The area of the mesh.

    """
    V, F = mesh
    V = np.asarray(V, dtype=np.float64, order="C")
    F = np.asarray(F, dtype=np.int32, order="C")
    return _measure.area(V, F)


@plugin(category="trimesh", pluggable_name="trimesh_volume")
def mesh_volume(mesh: VerticesFaces) -> float:
    """Compute the volume of a closed triangle mesh.

    Parameters
    ----------
    mesh
        The mesh.

    Returns
    -------
    float
        The volume of the mesh.

    Examples
    --------
    >>> from compas.geometry import Box
    >>> from compas_cgal.measure import mesh_volume

    >>> box = Box(1)
    >>> mesh = box.to_vertices_and_faces(triangulated=True)

    >>> mesh_volume(mesh)
    1.0

    """
    V, F = mesh
    V = np.asarray(V, dtype=np.float64, order="C")
    F = np.asarray(F, dtype=np.int32, order="C")
    return _measure.volume(V, F)


def mesh_centroid(mesh: VerticesFaces) -> list[float]:
    """Compute the centroid of a the volume of a closed triangle mesh.

    Parameters
    ----------
    mesh
        The mesh.

    Returns
    -------
    list[float]
        The centroid of the mesh.

    """
    V, F = mesh
    V = np.asarray(V, dtype=np.float64, order="C")
    F = np.asarray(F, dtype=np.int32, order="C")
    vector_of_double: _types_std.VectorDouble = _measure.centroid(V, F)
    return list(vector_of_double)


def _query_mesh_arrays(mesh):
    """校验三角面索引，避免转换时截断或回绕。"""
    vertices, faces = mesh
    V = np.asarray(vertices, dtype=np.float64, order="C")
    F = np.asarray(faces)
    if V.ndim != 2 or V.shape[1] != 3 or not np.isfinite(V).all():
        raise ValueError("Expected finite Nx3 vertices")
    if F.shape == (0,):
        F = np.empty((0, 3), dtype=np.int32)
    if F.ndim != 2 or F.shape[1] != 3 or F.dtype.kind not in "iu":
        raise ValueError("Expected Mx3 integer face indices")
    if F.size and (F.min() < 0 or F.max() >= len(V) or F.max() > np.iinfo(np.int32).max):
        raise ValueError("Face index out of range")
    return V, np.asarray(F, dtype=np.int32, order="C")


def get_face_areas(mesh: VerticesFaces) -> np.ndarray:
    """按原面顺序返回逐面面积。"""
    return _measure.face_areas(*_query_mesh_arrays(mesh)).reshape(-1)


def get_mesh_normals(mesh: VerticesFaces) -> tuple[np.ndarray, np.ndarray]:
    """返回面和顶点法线，分别保持输入顺序。"""
    return _measure.normals(*_query_mesh_arrays(mesh))


def get_sharp_edges(mesh: VerticesFaces, angle: float, *, include_boundary: bool = False) -> np.ndarray:
    """按二面折角（度）提取锐边，返回原顶点索引对。"""
    return _measure.sharp_edges(*_query_mesh_arrays(mesh), float(angle), include_boundary)


def get_face_component_ids(mesh: VerticesFaces) -> np.ndarray:
    """返回逐面的连通分量编号，只有共享边才算相连。"""
    return _measure.component_ids(*_query_mesh_arrays(mesh)).reshape(-1)
