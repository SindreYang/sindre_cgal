"""Geodesic distance computation using the heat method."""

from operator import index
from typing import List
from typing import Literal
from typing import Sequence
from typing import Tuple
from typing import Union
from typing import overload

import numpy as np
from compas.datastructures import Mesh
from numpy.typing import NDArray

from sindre_cgal import _types_std  # noqa: F401  # Load vector type bindings
from sindre_cgal._geodesics import ExactGeodesicSolver as _ExactGeodesicSolver
from sindre_cgal._geodesics import HeatGeodesicSolver as _HeatGeodesicSolver
from sindre_cgal._geodesics import exact_geodesic_distances as _exact_geodesic_distances
from sindre_cgal._geodesics import exact_geodesic_distances_from_points as _exact_geodesic_distances_from_points
from sindre_cgal._geodesics import geodesic_isolines as _geodesic_isolines
from sindre_cgal._geodesics import geodesic_isolines_split as _geodesic_isolines_split
from sindre_cgal._geodesics import heat_geodesic_distances as _heat_geodesic_distances
from sindre_cgal.types import PolylinesNumpy
from sindre_cgal.types import VerticesFaces
from sindre_cgal.types import VerticesFacesNumpy

__all__ = [
    "heat_geodesic_distances",
    "HeatGeodesicSolver",
    "exact_geodesic_distances",
    "exact_geodesic_distances_from_points",
    "ExactGeodesicSolver",
    "geodesic_isolines_split",
    "geodesic_isolines",
]

MeshInput = Union[Mesh, VerticesFaces]
"""A triangulated mesh, accepted either as a :class:`compas.datastructures.Mesh`
or as a :attr:`sindre_cgal.types.VerticesFaces` tuple of vertices and faces."""

PointsLike = Union[NDArray, Sequence[Sequence[float]]]
"""Source points, as an (S, 3) array or a sequence of XYZ triples such as a list of
:class:`compas.geometry.Point`."""


FaceLocation = Tuple[int, Sequence[float]]
"""原始面行号，以及按该行顶点顺序给出的三个重心权重。"""


def _as_face_locations(locations: Sequence[FaceLocation], face_rows: NDArray) -> list[tuple[int, list[int], list[float]]]:
    """校验明确面位置，不截断浮点面号，也不允许整数溢出。"""
    result = []
    for face, weights in locations:
        try:
            if isinstance(face, (bool, np.bool_)):
                raise TypeError
            face = index(face)
        except TypeError:
            raise ValueError("Face location index must be an integer") from None
        if not 0 <= face < len(face_rows):
            raise ValueError("Face location index out of range")
        weights = np.asarray(weights)
        if weights.shape != (3,) or weights.dtype.kind not in "fiu":
            raise ValueError("Face location requires three real barycentric weights")
        result.append((face, face_rows[face].tolist(), weights.astype(np.float64).tolist()))
    return result


def _as_query_xyz(points, name):
    """校验新的连续坐标批次；空批次保留 (0,3) 形状。"""
    rows = np.asarray(points, dtype=np.float64, order="C")
    if rows.shape == (0,):
        rows = rows.reshape(0, 3)
    if rows.ndim != 2 or rows.shape[1] != 3 or not np.isfinite(rows).all():
        raise ValueError(f"Expected finite Nx3 {name}")
    return rows


def _as_query_indices(values, name):
    """不把布尔、小数或超大整数截断为顶点或源编号。"""
    result = []
    for value in values:
        try:
            if isinstance(value, (bool, np.bool_)):
                raise TypeError
            row = index(value)
        except TypeError:
            raise ValueError(f"{name} must be integer indices") from None
        if not 0 <= row <= np.iinfo(np.int32).max:
            raise ValueError(f"{name} index out of range")
        result.append(row)
    return result


def _as_vertices_faces(mesh: MeshInput) -> Tuple[NDArray, NDArray]:
    """Coerce a mesh (compas ``Mesh`` or ``(V, F)`` tuple) to CGAL-ready arrays.

    Single marshalling seam for every geodesics entry point: vertices as a
    C-contiguous ``float64`` Nx3 array, faces as a C-contiguous ``int32`` Fx3
    array. The mesh must be triangulated.
    """
    if isinstance(mesh, Mesh):
        V, F = mesh.to_vertices_and_faces()
    else:
        V, F = mesh
    V = np.asarray(V, dtype=np.float64, order="C")
    F = np.asarray(F, dtype=np.int32, order="C")
    return V, F


@overload
def heat_geodesic_distances(mesh: Mesh, sources: List[int]) -> NDArray: ...
@overload
def heat_geodesic_distances(mesh: VerticesFaces, sources: List[int]) -> NDArray: ...
def heat_geodesic_distances(mesh: MeshInput, sources: List[int]) -> NDArray:
    """Compute geodesic distances from source vertices using the heat method.

    Heat method (Crane et al. 2017) with a Dirichlet-constrained Poisson step:
    the distance is exactly 0 at every source vertex and remains accurate for
    multi-vertex source sets (e.g. all boundary vertices of an open mesh).

    Parameters
    ----------
    mesh : :attr:`sindre_cgal.geodesics.MeshInput`
        A triangulated mesh, either a :class:`compas.datastructures.Mesh`
        or a :attr:`sindre_cgal.types.VerticesFaces` tuple of vertices and faces.
    sources : List[int]
        Source vertex indices (at least one; out-of-range indices are ignored).

    Returns
    -------
    NDArray
        Geodesic distances from the nearest source to each vertex.
        Shape is (n_vertices,).

    Raises
    ------
    ValueError
        If no valid source vertex index is given.
    RuntimeError
        If a connected component of the mesh contains no source vertex.

    Examples
    --------
    >>> from compas.geometry import Box
    >>> from sindre_cgal.geodesics import heat_geodesic_distances
    >>> box = Box(1)
    >>> mesh = box.to_vertices_and_faces(triangulated=True)
    >>> distances = heat_geodesic_distances(mesh, [0])  # distances from vertex 0

    """
    V, F = _as_vertices_faces(mesh)
    result = _heat_geodesic_distances(V, F, sources)
    return result.flatten()


class HeatGeodesicSolver:
    """Precomputed heat method solver for repeated geodesic queries.

    Use this class when computing geodesic distances from multiple
    different sources on the same mesh. The expensive precomputation
    is done once in the constructor, and solve() can be called many
    times efficiently.

    Parameters
    ----------
    mesh : :attr:`sindre_cgal.geodesics.MeshInput`
        A triangulated mesh, either a :class:`compas.datastructures.Mesh`
        or a :attr:`sindre_cgal.types.VerticesFaces` tuple of vertices and faces.

    Examples
    --------
    >>> from compas.geometry import Sphere
    >>> from sindre_cgal.geodesics import HeatGeodesicSolver
    >>> sphere = Sphere(1.0)
    >>> mesh = sphere.to_vertices_and_faces(u=32, v=32, triangulated=True)
    >>> solver = HeatGeodesicSolver(mesh)  # precomputation happens here
    >>> d0 = solver.solve([0])  # distances from vertex 0
    >>> d1 = solver.solve([1])  # distances from vertex 1 (fast, reuses precomputation)

    """

    @overload
    def __init__(self, mesh: Mesh) -> None: ...
    @overload
    def __init__(self, mesh: VerticesFaces) -> None: ...
    def __init__(self, mesh: MeshInput) -> None:
        V, F = _as_vertices_faces(mesh)
        self._solver = _HeatGeodesicSolver(V, F)

    def solve(self, sources: List[int]) -> NDArray:
        """Compute geodesic distances from source vertices.

        Parameters
        ----------
        sources : List[int]
            Source vertex indices.

        Returns
        -------
        NDArray
            Geodesic distances from the nearest source to each vertex.
            Shape is (n_vertices,).

        """
        result = self._solver.solve(sources)
        return result.flatten()

    @property
    def num_vertices(self) -> int:
        """Number of vertices in the mesh."""
        return self._solver.num_vertices


@overload
def geodesic_isolines_split(mesh: Mesh, sources: List[int], isovalues: List[float]) -> List[VerticesFacesNumpy]: ...
@overload
def geodesic_isolines_split(mesh: VerticesFaces, sources: List[int], isovalues: List[float]) -> List[VerticesFacesNumpy]: ...
def geodesic_isolines_split(mesh: MeshInput, sources: List[int], isovalues: List[float]) -> List[VerticesFacesNumpy]:
    """Split mesh into components along geodesic isolines.

    Computes geodesic distances from sources, refines the mesh along
    specified isovalue thresholds, and splits into connected components.

    Parameters
    ----------
    mesh : :attr:`sindre_cgal.geodesics.MeshInput`
        A triangulated mesh, either a :class:`compas.datastructures.Mesh`
        or a :attr:`sindre_cgal.types.VerticesFaces` tuple of vertices and faces.
    sources : List[int]
        Source vertex indices for geodesic distance computation.
    isovalues : List[float]
        Isovalue thresholds for splitting. The mesh will be refined
        along curves where the geodesic distance equals each isovalue,
        then split into connected components.

    Returns
    -------
    List[:attr:`sindre_cgal.types.VerticesFacesNumpy`]
        List of mesh components as (vertices, faces) tuples.

    Examples
    --------
    >>> from compas.geometry import Sphere
    >>> from sindre_cgal.geodesics import geodesic_isolines_split
    >>> sphere = Sphere(1.0)
    >>> mesh = sphere.to_vertices_and_faces(u=32, v=32, triangulated=True)
    >>> components = geodesic_isolines_split(mesh, [0], [0.5, 1.0, 1.5])
    >>> len(components)  # Number of mesh strips

    """
    V, F = _as_vertices_faces(mesh)
    vertices_list, faces_list = _geodesic_isolines_split(V, F, sources, isovalues)
    return list(zip(vertices_list, faces_list))


@overload
def geodesic_isolines(mesh: Mesh, sources: List[int], isovalues: List[float]) -> PolylinesNumpy: ...
@overload
def geodesic_isolines(mesh: VerticesFaces, sources: List[int], isovalues: List[float]) -> PolylinesNumpy: ...
def geodesic_isolines(mesh: MeshInput, sources: List[int], isovalues: List[float]) -> PolylinesNumpy:
    """Extract isoline polylines from geodesic distance field.

    Computes geodesic distances and extracts polylines along specified isovalues.

    Parameters
    ----------
    mesh : :attr:`sindre_cgal.geodesics.MeshInput`
        A triangulated mesh, either a :class:`compas.datastructures.Mesh`
        or a :attr:`sindre_cgal.types.VerticesFaces` tuple of vertices and faces.
    sources : List[int]
        Source vertex indices for geodesic distance computation.
    isovalues : List[float]
        Isovalue thresholds for isoline extraction.

    Returns
    -------
    :attr:`sindre_cgal.types.PolylinesNumpy`
        List of polyline segments as Nx3 arrays of points.

    """
    V, F = _as_vertices_faces(mesh)
    return list(_geodesic_isolines(V, F, sources, isovalues))


def _as_source_points(points: PointsLike) -> NDArray:
    """Coerce and validate source points to a C-contiguous float64 (S, 3) array.

    Single seam for every point-source entry point. An empty array is rejected here
    rather than in the binding: nanobind cannot bind a zero-row array to an
    ``Eigen::Ref``, so it would raise ``TypeError`` before the binding's own check.
    """
    P = np.asarray(points, dtype=np.float64, order="C")
    if P.ndim != 2 or P.shape[1] != 3:
        raise ValueError(f"source points require shape (S, 3), got {P.shape}")
    if P.shape[0] == 0:
        raise ValueError("at least one source point is required")
    return P


@overload
def exact_geodesic_distances(mesh: MeshInput, sources: List[int], *, return_sources: Literal[False] = False) -> NDArray: ...
@overload
def exact_geodesic_distances(mesh: MeshInput, sources: List[int], *, return_sources: Literal[True]) -> Tuple[NDArray, NDArray]: ...
def exact_geodesic_distances(mesh: MeshInput, sources: List[int], *, return_sources: bool = False) -> Union[NDArray, Tuple[NDArray, NDArray]]:
    """Exact polyhedral geodesic distances from a set of source vertices.

    Computes the exact polyhedral geodesic (CGAL's `Surface_mesh_shortest_path`),
    evaluated in floating-point arithmetic: the algorithm is exact, its constructions
    are double precision. Distances are exactly 0 at every source vertex and the
    gradient magnitude is 1 by construction, which is what makes this backend usable
    as an accuracy reference for :func:`heat_geodesic_distances`.

    With ``return_sources=False`` the signature and return match
    :func:`heat_geodesic_distances` exactly, so the two backends are interchangeable
    at a call site.

    Cost differs sharply from the heat method even though the interfaces match. The
    heat method is two sparse solves; this is a whole-surface wavefront propagation,
    worst case O(n^2 log n) with sequence-tree memory. Measure before swapping one for
    the other on a large mesh.

    Parameters
    ----------
    mesh : :attr:`sindre_cgal.geodesics.MeshInput`
        A triangulated mesh, either a :class:`compas.datastructures.Mesh`
        or a :attr:`sindre_cgal.types.VerticesFaces` tuple of vertices and faces.
    sources : List[int]
        Source vertex indices (at least one; out-of-range indices are ignored and
        duplicates collapse).
    return_sources : bool, optional
        If True, also return which source each vertex's geodesic came from.

    Returns
    -------
    NDArray | Tuple[NDArray, NDArray]
        Geodesic distances from the nearest source to each vertex, shape (n_vertices,).
        If ``return_sources`` is True, additionally an int array of the same shape
        holding, for each vertex, the ORDINAL into ``sources`` of the nearest source,
        so that ``sources[ordinal]`` recovers the source vertex index.

    Raises
    ------
    ValueError
        If no valid source vertex index is given.
    RuntimeError
        If a connected component of the mesh contains no source.

    Examples
    --------
    >>> from compas.geometry import Box
    >>> from sindre_cgal.geodesics import exact_geodesic_distances
    >>> box = Box(1)
    >>> mesh = box.to_vertices_and_faces(triangulated=True)
    >>> distances = exact_geodesic_distances(mesh, [0])

    """
    V, F = _as_vertices_faces(mesh)
    distances, nearest = _exact_geodesic_distances(V, F, sources)
    if return_sources:
        return distances.flatten(), nearest.flatten()
    return distances.flatten()


@overload
def exact_geodesic_distances_from_points(mesh: MeshInput, points: PointsLike, *, return_sources: Literal[False] = False) -> NDArray: ...
@overload
def exact_geodesic_distances_from_points(mesh: MeshInput, points: PointsLike, *, return_sources: Literal[True]) -> Tuple[NDArray, NDArray]: ...
def exact_geodesic_distances_from_points(mesh: MeshInput, points: PointsLike, *, return_sources: bool = False) -> Union[NDArray, Tuple[NDArray, NDArray]]:
    """Exact geodesic distances from source points located on the surface.

    Unlike vertex sources, a source point may sit anywhere on a face. This is the
    entry point to use when the sources are samples of a curve lying on the surface:
    seeding the samples themselves avoids the error incurred by substituting the
    nearest mesh vertex for each one, which is bounded below by the edge length.

    There is no heat-method counterpart. A heat source is an indicator on vertices,
    and a face-interior source cannot be expressed without splitting the mesh.

    Parameters
    ----------
    mesh : :attr:`sindre_cgal.geodesics.MeshInput`
        A triangulated mesh, either a :class:`compas.datastructures.Mesh`
        or a :attr:`sindre_cgal.types.VerticesFaces` tuple of vertices and faces.
    points : :attr:`sindre_cgal.geodesics.PointsLike`
        Source points, e.g. a list of :class:`compas.geometry.Point`. Each is located on the surface, being
        projected to the closest point on the closest face. Callers that must bound
        that projection should compose with
        :func:`sindre_cgal.projection.project_points_on_mesh`, which owns
        point-to-mesh proximity.

        Unlike vertex sources, duplicate points are **not** collapsed: doing so would
        require an equality test on coordinates, that is a positional tolerance, which
        this module does not own. A repeated point leaves the distance field unchanged
        and simply consumes an ordinal.
    return_sources : bool, optional
        If True, also return which source each vertex's geodesic came from.

    Returns
    -------
    NDArray | Tuple[NDArray, NDArray]
        Geodesic distances from the nearest source point to each vertex, shape
        (n_vertices,). If ``return_sources`` is True, additionally the ORDINAL into
        ``points`` of the nearest source, per vertex.

    Raises
    ------
    ValueError
        If ``points`` is empty, not (S, 3), or contains non-finite coordinates.
    RuntimeError
        If a connected component of the mesh contains no source.

    """
    V, F = _as_vertices_faces(mesh)
    P = _as_source_points(points)
    distances, nearest = _exact_geodesic_distances_from_points(V, F, P)
    if return_sources:
        return distances.flatten(), nearest.flatten()
    return distances.flatten()


class ExactGeodesicSolver:
    """Exact geodesic solver retaining one mesh across source sets.

    Use this when computing exact geodesics from several source sets on the same mesh.
    What is reused is narrower than for :class:`HeatGeodesicSolver`, and worth knowing:
    the CGAL mesh and its index maps are built once, and the AABB tree needed to locate
    source points is built on the first such query and never again. The wavefront
    propagation itself belongs to one source set and is redone per solve -- unlike the
    heat method's factorization, it is not reusable in principle.

    Parameters
    ----------
    mesh : :attr:`sindre_cgal.geodesics.MeshInput`
        A triangulated mesh, either a :class:`compas.datastructures.Mesh`
        or a :attr:`sindre_cgal.types.VerticesFaces` tuple of vertices and faces.

    Examples
    --------
    >>> from compas.geometry import Sphere
    >>> from sindre_cgal.geodesics import ExactGeodesicSolver
    >>> sphere = Sphere(1.0)
    >>> mesh = sphere.to_vertices_and_faces(u=32, v=32, triangulated=True)
    >>> solver = ExactGeodesicSolver(mesh)
    >>> d0 = solver.solve([0])
    >>> d1 = solver.solve([1])

    """

    @overload
    def __init__(self, mesh: Mesh) -> None: ...
    @overload
    def __init__(self, mesh: VerticesFaces) -> None: ...
    def __init__(self, mesh: MeshInput) -> None:
        V, F = mesh.to_vertices_and_faces() if isinstance(mesh, Mesh) else mesh
        V = np.asarray(V, dtype=np.float64, order="C")
        F = np.asarray(F)
        if F.ndim != 2 or F.shape[1] != 3 or F.dtype.kind not in "iu":
            raise ValueError("Expected Mx3 integer face indices")
        if F.size and (F.min() < 0 or F.max() >= len(V) or F.max() > np.iinfo(np.int32).max):
            raise ValueError("Face index out of range")
        self._face_rows = np.array(F, dtype=np.int32, order="C", copy=True)
        self._solver = _ExactGeodesicSolver(V, self._face_rows)

    @overload
    def solve(self, sources: List[int], *, return_sources: Literal[False] = False) -> NDArray: ...
    @overload
    def solve(self, sources: List[int], *, return_sources: Literal[True]) -> Tuple[NDArray, NDArray]: ...
    def solve(self, sources: List[int], *, return_sources: bool = False) -> Union[NDArray, Tuple[NDArray, NDArray]]:
        """Exact geodesic distances from source vertices.

        Parameters
        ----------
        sources : List[int]
            Source vertex indices.
        return_sources : bool, optional
            If True, also return the ordinal into ``sources`` of the nearest source
            per vertex.

        Returns
        -------
        NDArray | Tuple[NDArray, NDArray]
            Distances of shape (n_vertices,), optionally with nearest-source ordinals.

        """
        distances, nearest = self._solver.solve(sources)
        if return_sources:
            return distances.flatten(), nearest.flatten()
        return distances.flatten()

    @overload
    def solve_from_points(self, points: PointsLike, *, return_sources: Literal[False] = False) -> NDArray: ...
    @overload
    def solve_from_points(self, points: PointsLike, *, return_sources: Literal[True]) -> Tuple[NDArray, NDArray]: ...
    def solve_from_points(self, points: PointsLike, *, return_sources: bool = False) -> Union[NDArray, Tuple[NDArray, NDArray]]:
        """Exact geodesic distances from source points located on the surface.

        Parameters
        ----------
        points : :attr:`sindre_cgal.geodesics.PointsLike`
            Source points, e.g. a list of :class:`compas.geometry.Point`. Duplicates are
            not collapsed; see :func:`exact_geodesic_distances_from_points`.
        return_sources : bool, optional
            If True, also return the ordinal into ``points`` of the nearest source
            per vertex.

        Returns
        -------
        NDArray | Tuple[NDArray, NDArray]
            Distances of shape (n_vertices,), optionally with nearest-source ordinals.

        """
        P = _as_source_points(points)
        distances, nearest = self._solver.solve_from_points(P)
        if return_sources:
            return distances.flatten(), nearest.flatten()
        return distances.flatten()

    def get_shortest_paths(self, sources: Sequence[int], targets: Sequence[int]):
        """查询目标顶点到最近源顶点的曲面路径。

        返回 (路径列表, 距离, 源列表位置)。路径从目标指向源；
        不可达目标对应空路径、无穷距离和 -1。
        """
        paths, distances, source_ids = self._solver.paths(sources, targets)
        return [np.asarray(path).copy() for path in paths], distances.reshape(-1), source_ids.reshape(-1)

    def get_shortest_paths_from_points(self, sources: PointsLike, targets: PointsLike):
        """将三维源与目标投影到曲面，返回目标到源的真实曲面路径。

        距离只计投影后的曲面路径，不计输入点离开曲面的距离。
        """
        paths, distances, source_ids = self._solver.paths_from_points(
            _as_source_points(sources), _as_source_points(targets),
        )
        return [np.asarray(path).copy() for path in paths], distances.reshape(-1), source_ids.reshape(-1)

    def get_shortest_paths_from_face_locations(
        self, sources: Sequence[FaceLocation], targets: Sequence[FaceLocation]
    ) -> tuple[list[NDArray], NDArray, NDArray]:
        """查询指定曲面位置到最近源位置的路径，不进行 XYZ 投影。

        每个位置是 (原始面行号, 三个重心坐标)，坐标顺序与输入三角面
        的顶点顺序相同。坐标须有限且非负，和须在 1 的 1e-8 范围内。
        网格不得包含退化三角面；距离用输入网格的长度单位表示。
        返回 (路径列表, 距离, 源列表位置)。路径从目标指向源；
        不可达目标对应空路径、无穷距离和 -1。
        """
        paths, distances, source_ids = self._solver.paths_from_face_locations(
            _as_face_locations(sources, self._face_rows), _as_face_locations(targets, self._face_rows)
        )
        return [np.asarray(path).copy() for path in paths], distances.reshape(-1), source_ids.reshape(-1)

    def get_distances_to_vertices(self, targets, *, sources=None):
        """仅查询目标顶点子集，保留重复目标及输入顺序。

        返回 (距离, 最近源编号)，不可达为 (inf, -1)。传入 sources 时
        本次替换源集，编号为源列表位置；省略则保留现有源和编辑 ID。
        """
        targets = _as_query_indices(targets, "Target vertex")
        if sources is None:
            return self._solver.distances_to_vertices(targets)
        return self._solver.distances_from_vertices(_as_query_indices(sources, "Source vertex"), targets)

    def get_distances_to_face_locations(self, targets):
        """从现有源集查询连续曲面点的距离和最近源编号，不生成路径。"""
        return self._solver.distances_to_faces(_as_face_locations(targets, self._face_rows))

    def get_distances_from_face_locations(self, sources, targets):
        """使用显式曲面源，仅查询连续点距离与最近源列表位置。"""
        return self._solver.distances_from_faces(
            _as_face_locations(sources, self._face_rows), _as_face_locations(targets, self._face_rows)
        )

    def _in_input_face_order(self, face, native_corners, native_weights):
        lookup = dict(zip(native_corners, native_weights))
        return tuple(lookup[v] for v in self._face_rows[face])

    def _simplex_batch(self, batch):
        paths, distances, source_ids = batch
        decoded = []
        for path in paths:
            steps = []
            for event in path:
                if event[0] == "face":
                    kind, face, corners, weights = event
                    steps.append((kind, face, self._in_input_face_order(face, corners, weights)))
                else:
                    steps.append(event)
            decoded.append(steps)
        return decoded, distances, source_ids

    def get_shortest_path_simplices_from_face_locations(self, sources, targets):
        """原生有序单纯形路径，从目标到源；不可达时路径为空。

        元素为 ("vertex", 顶点行号)、("halfedge", 半边号, 起点行号, 终点行号, t)
        或 ("face", 面行号, 重心三元组)。t 权重对应终点。
        返回 (路径列表, 距离, 最近源列表位置)。
        """
        return self._simplex_batch(self._solver.simplices_from_faces(
            _as_face_locations(sources, self._face_rows), _as_face_locations(targets, self._face_rows)
        ))

    def get_shortest_path_simplices_to_vertices(self, targets):
        """从当前源集查询目标顶点的原生单纯形序列和源编号。"""
        return self._simplex_batch(self._solver.simplices_to_vertices(
            _as_query_indices(targets, "Target vertex")
        ))

    def _location_batch(self, batch):
        faces, vertices, weights = batch
        ordered = np.full(weights.shape, np.nan)
        for i in np.flatnonzero(faces >= 0):
            ordered[i] = self._in_input_face_order(faces[i], vertices[i], weights[i])
        return faces, ordered

    def get_face_locations(self, points):
        """返回每个三维点最近曲面位置的原始面行号和按原面排列的重心。"""
        return self._location_batch(self._solver.locate_points(_as_query_xyz(points, "query points")))

    def get_ray_face_locations(self, origins, directions):
        """返回射线最近点交的面行号与重心，不将共面交叠段视为点交。

        directions 为方向而非终点；无点交时面号为 -1，权重为 NaN。
        """
        return self._location_batch(self._solver.locate_rays(
            _as_query_xyz(origins, "ray origins"), _as_query_xyz(directions, "ray directions")
        ))

    def add_vertex_sources(self, sources):
        """追加顶点源并返回稳定源 ID；首次编辑从空源集开始。"""
        return self._solver.add_vertex_sources(_as_query_indices(sources, "Source vertex"))

    def add_face_sources(self, sources):
        """追加带原始面身份的连续曲面源并返回稳定源 ID。"""
        return self._solver.add_face_sources(_as_face_locations(sources, self._face_rows))

    def remove_sources(self, source_ids):
        """按稳定源 ID 删除；源变更后 CGAL 在下一次查询重建序列树。"""
        self._solver.remove_sources(_as_query_indices(source_ids, "Source ID"))

    def clear_sources(self):
        """清空当前源集；已发出的编辑 ID 不会复用。"""
        self._solver.clear_sources()

    def get_source_ids(self):
        """查询当前通过 add_* 编辑建立的稳定源 ID。

        传入整组源的既有查询会替换活动源集，返回的是对应源列表序号，
        不延续之前的编辑 ID。
        """
        return self._solver.get_source_ids()

    @property
    def num_vertices(self) -> int:
        """Number of vertices in the mesh."""
        return self._solver.num_vertices
