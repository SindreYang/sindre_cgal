"""基于 CGAL 的三角网格布尔运算。

无三角面的操作数视作空集，先检查全部输入，再在 Python 层应用集合恒等式。
被保留的网格不重新剖分；带来源的接口仍返回其原始操作数和面行号。
如果 CGAL 报告无法产生流形结果，布尔运算（含边、面来源和链式版本）抛出
RuntimeError，不把失败伪装为成功的空网格。
"""

from typing import Iterable
from typing import Literal

import numpy as np
from compas.plugins import plugin

from sindre_cgal import _booleans  # type: ignore

from ._mesh_query import _query_mesh_arrays
from .types import VerticesFaces
from .types import VerticesFacesEdgesNumpy
from .types import VerticesFacesNumpy
from .types import VerticesFacesSourceNumpy

_INT32_INDEX_LIMIT = int(np.iinfo(np.int32).max)


def _checked_boolean_mesh(mesh: VerticesFaces) -> VerticesFacesNumpy:
    """在转 int32 前检查局部三角坐标和索引；保留空面操作数。"""
    vertices, faces = mesh
    coordinates = np.asarray(vertices)
    indices = np.asarray(faces)
    if coordinates.shape == (0,) and indices.shape in ((0,), (0, 3)):
        coordinates = np.empty((0, 3), dtype=np.float64)
    if indices.shape == (0, 3):
        # 空面没有实际索引，保留旧接口接受的空 float64 数组。
        indices = np.empty((0, 3), dtype=np.int32)
    V, F = _query_mesh_arrays((coordinates, indices))
    if len(V) > _INT32_INDEX_LIMIT or len(F) > _INT32_INDEX_LIMIT:
        raise ValueError("Mesh exceeds int32 indexing")
    return V, F



def _empty_mesh() -> VerticesFacesNumpy:
    """创建不含任何几何的独立结果。"""
    return np.empty((0, 3), dtype=np.float64), np.empty((0, 3), dtype=np.int32)


def _empty_operand_result(A, B, operation):
    """只在某一操作数无面时应用集合恒等式，并标识保留的原始网格。"""
    has_a, has_b = bool(len(A[1])), bool(len(B[1]))
    if has_a and has_b:
        return None
    if operation in ("difference", "split"):
        source = 0 if has_a else None
    elif operation == "union":
        source = 0 if has_a else 1 if has_b else None
    elif operation == "intersection":
        source = None
    else:
        return None
    return _copy_boolean_mesh((A, B), source), source


def _copy_boolean_mesh(meshes, source) -> VerticesFacesNumpy:
    """空集合恒等式返回新数组，不把调用方输入直接作为可修改结果。"""
    if source is None:
        return _empty_mesh()
    V, F = meshes[source]
    return V.copy(), F.copy()


def _identity_source(F, source):
    """未进行几何切分的返回面保留原始网格号与原始行号。"""
    labels = np.empty((len(F), 2), dtype=np.int32)
    if len(F):
        labels[:, 0] = source
        labels[:, 1] = np.arange(len(F), dtype=np.int32)
    return labels


def _boolean(
    A: VerticesFaces,
    B: VerticesFaces,
    operation: Literal["union", "difference", "intersection"],
) -> VerticesFacesNumpy:
    """Wrapper for all boolean operations.

    Parameters
    ----------
    A
        Mesh A.
    B
        Mesh B.
    operation
        The type of boolean operation.

    Returns
    -------
    VerticesFacesNumpy

    Raises
    ------
    NotImplementedError
        If the operation type is not supported.

    """
    VA, FA = _checked_boolean_mesh(A)
    VB, FB = _checked_boolean_mesh(B)
    direct = _empty_operand_result((VA, FA), (VB, FB), operation)
    if direct is not None:
        geometry, _ = direct
        return geometry

    if operation == "union":
        result = _booleans.boolean_union(VA, FA, VB, FB)
    elif operation == "difference":
        result = _booleans.boolean_difference(VA, FA, VB, FB)
    elif operation == "intersection":
        result = _booleans.boolean_intersection(VA, FA, VB, FB)
    elif operation == "split":
        result = _booleans.split(VA, FA, VB, FB)
    else:
        raise NotImplementedError

    return result


@plugin(category="booleans", pluggable_name="boolean_union_mesh_mesh")
def boolean_union_mesh_mesh(
    A: VerticesFaces,
    B: VerticesFaces,
) -> VerticesFacesNumpy:
    """Boolean union of two meshes.

    Parameters
    ----------
    A
        Mesh A.
    B
        Mesh B.

    Returns
    -------
    VerticesFacesNumpy

    Examples
    --------
    >>> from compas.geometry import Box, Sphere, Polyhedron
    >>> from sindre_cgal.booleans import boolean_union_mesh_mesh

    >>> box = Box(1)
    >>> sphere = Sphere(0.5, point=[1, 1, 1])

    >>> A = box.to_vertices_and_faces(triangulated=True)
    >>> B = sphere.to_vertices_and_faces(u=32, v=32, triangulated=True)

    >>> C = boolean_union_mesh_mesh(A, B)
    >>> shape = Polyhedron(*C)

    """
    return _boolean(A, B, "union")


@plugin(category="booleans", pluggable_name="boolean_difference_mesh_mesh")
def boolean_difference_mesh_mesh(
    A: VerticesFaces,
    B: VerticesFaces,
) -> VerticesFacesNumpy:
    """Boolean difference of two meshes.

    Parameters
    ----------
    A
        Mesh A.
    B
        Mesh B.

    Returns
    -------
    VerticesFacesNumpy

    Examples
    --------
    >>> from compas.geometry import Box, Sphere, Polyhedron
    >>> from sindre_cgal.booleans import boolean_difference_mesh_mesh

    >>> box = Box(1)
    >>> sphere = Sphere(0.5, point=[1, 1, 1])

    >>> A = box.to_vertices_and_faces(triangulated=True)
    >>> B = sphere.to_vertices_and_faces(u=32, v=32, triangulated=True)

    >>> C = boolean_difference_mesh_mesh(A, B)
    >>> shape = Polyhedron(*C)

    """
    return _boolean(A, B, "difference")


@plugin(category="booleans", pluggable_name="boolean_intersection_mesh_mesh")
def boolean_intersection_mesh_mesh(
    A: VerticesFaces,
    B: VerticesFaces,
) -> VerticesFacesNumpy:
    """Boolean intersection of two meshes.

    Parameters
    ----------
    A
        Mesh A.
    B
        Mesh B.

    Returns
    -------
    VerticesFacesNumpy

    Examples
    --------
    >>> from compas.geometry import Box, Sphere, Polyhedron
    >>> from sindre_cgal.booleans import boolean_intersection_mesh_mesh

    >>> box = Box(1)
    >>> sphere = Sphere(0.5, point=[1, 1, 1])

    >>> A = box.to_vertices_and_faces(triangulated=True)
    >>> B = sphere.to_vertices_and_faces(u=32, v=32, triangulated=True)

    >>> C = boolean_intersection_mesh_mesh(A, B)
    >>> shape = Polyhedron(*C)

    """
    return _boolean(A, B, "intersection")


@plugin(category="booleans", pluggable_name="split_mesh_mesh")
def split_mesh_mesh(
    A: VerticesFaces,
    B: VerticesFaces,
) -> VerticesFacesNumpy:
    """Split one mesh with another.

    Parameters
    ----------
    A
        Mesh A.
    B
        Mesh B.

    Returns
    -------
    VerticesFacesNumpy

    Examples
    --------
    >>> from compas.geometry import Box, Sphere, Polyhedron
    >>> from sindre_cgal.booleans import split_mesh_mesh

    >>> box = Box(1)
    >>> sphere = Sphere(0.5, point=[1, 1, 1])

    >>> A = box.to_vertices_and_faces(triangulated=True)
    >>> B = sphere.to_vertices_and_faces(u=32, v=32, triangulated=True)

    >>> V, F = split_mesh_mesh(A, B)
    >>> shape = Polyhedron(V.tolist(), F.tolist())

    """
    return _boolean(A, B, "split")  # type: ignore


split = split_mesh_mesh


def _boolean_with_edges(
    A: VerticesFaces,
    B: VerticesFaces,
    operation: Literal["union", "difference", "intersection"],
) -> VerticesFacesEdgesNumpy:
    VA, FA = _checked_boolean_mesh(A)
    VB, FB = _checked_boolean_mesh(B)
    direct = _empty_operand_result((VA, FA), (VB, FB), operation)
    if direct is not None:
        geometry, _ = direct
        return (*geometry, np.empty((0, 2), dtype=np.int32))

    if operation == "union":
        return _booleans.boolean_union_with_edges(VA, FA, VB, FB)
    if operation == "difference":
        return _booleans.boolean_difference_with_edges(VA, FA, VB, FB)
    if operation == "intersection":
        return _booleans.boolean_intersection_with_edges(VA, FA, VB, FB)
    raise NotImplementedError(operation)


def boolean_union_mesh_mesh_with_edges(A: VerticesFaces, B: VerticesFaces) -> VerticesFacesEdgesNumpy:
    """Boolean union returning (V, F, E) where E lists vertex-index pairs of intersection-curve edges.

    The edges are the corefinement intersection curve in the output mesh and can be
    used to recover clean polygonal outlines / face groupings without remeshing.
    See CGAL discussion #8711.
    """
    return _boolean_with_edges(A, B, "union")


def boolean_difference_mesh_mesh_with_edges(A: VerticesFaces, B: VerticesFaces) -> VerticesFacesEdgesNumpy:
    """Boolean difference returning (V, F, E). See `boolean_union_mesh_mesh_with_edges`."""
    return _boolean_with_edges(A, B, "difference")


def boolean_intersection_mesh_mesh_with_edges(A: VerticesFaces, B: VerticesFaces) -> VerticesFacesEdgesNumpy:
    """Boolean intersection returning (V, F, E). See `boolean_union_mesh_mesh_with_edges`."""
    return _boolean_with_edges(A, B, "intersection")


def _concat_meshes(meshes: Iterable[VerticesFaces]) -> VerticesFacesNumpy:
    Vs: list[np.ndarray] = []
    Fs: list[np.ndarray] = []
    offset = total_faces = 0
    for mesh in meshes:
        V, F = _checked_boolean_mesh(mesh)
        if not len(F):
            continue
        next_offset = offset + len(V)
        total_faces += len(F)
        if next_offset > _INT32_INDEX_LIMIT or total_faces > _INT32_INDEX_LIMIT:
            raise ValueError("Combined mesh exceeds int32 indexing")
        Vs.append(V)
        Fs.append(F + offset)
        offset = next_offset
    if not Vs:
        return np.zeros((0, 3), dtype=np.float64), np.zeros((0, 3), dtype=np.int32)
    return np.vstack(Vs), np.vstack(Fs)


def _boolean_with_face_source(
    A: VerticesFaces,
    B: VerticesFaces,
    operation: Literal["union", "difference", "intersection"],
) -> VerticesFacesSourceNumpy:
    VA, FA = _checked_boolean_mesh(A)
    VB, FB = _checked_boolean_mesh(B)
    direct = _empty_operand_result((VA, FA), (VB, FB), operation)
    if direct is not None:
        geometry, source = direct
        return (*geometry, _identity_source(geometry[1], source))

    if operation == "union":
        return _booleans.boolean_union_with_face_source(VA, FA, VB, FB)
    if operation == "difference":
        return _booleans.boolean_difference_with_face_source(VA, FA, VB, FB)
    if operation == "intersection":
        return _booleans.boolean_intersection_with_face_source(VA, FA, VB, FB)
    raise NotImplementedError(operation)


def boolean_union_mesh_mesh_with_face_source(A: VerticesFaces, B: VerticesFaces) -> VerticesFacesSourceNumpy:
    """Boolean union returning (V, F, S) where S[i] = [mesh_id, face_id] of the input face that produced output face i.

    `mesh_id` is 0 for A and 1 for B; `face_id` is the original face index into FA / FB.
    Tracking is done through a CGAL corefinement visitor so face splits during the
    boolean are correctly propagated to all sub-faces.
    """
    return _boolean_with_face_source(A, B, "union")


def boolean_difference_mesh_mesh_with_face_source(A: VerticesFaces, B: VerticesFaces) -> VerticesFacesSourceNumpy:
    """Boolean difference returning (V, F, S). See `boolean_union_mesh_mesh_with_face_source`."""
    return _boolean_with_face_source(A, B, "difference")


def boolean_intersection_mesh_mesh_with_face_source(A: VerticesFaces, B: VerticesFaces) -> VerticesFacesSourceNumpy:
    """Boolean intersection returning (V, F, S). See `boolean_union_mesh_mesh_with_face_source`."""
    return _boolean_with_face_source(A, B, "intersection")


_OP_CODES = {"union": 0, "difference": 1, "intersection": 2, "xor": 3}



def _nonempty_chain_plan(f_counts, op_codes):
    """用空集合恒等式删减操作数，不重排余下的非空布尔步骤。"""
    ids = [0] if f_counts[0] else []
    ops = []
    for mesh_id, op in enumerate(op_codes, start=1):
        if not ids:
            # ∅ ∪ B 与 ∅ Δ B 等于 B；其余操作仍为空。
            if f_counts[mesh_id] and op in (_OP_CODES["union"], _OP_CODES["xor"]):
                ids.append(mesh_id)
        elif not f_counts[mesh_id]:
            if op == _OP_CODES["intersection"]:
                ids.clear()
                ops.clear()
        else:
            ids.append(mesh_id)
            ops.append(op)
    return ids, ops


def boolean_chain(
    meshes: Iterable[VerticesFaces],
    operations: Iterable[Literal["union", "difference", "intersection", "xor"]],
    hybrid: bool = False,
) -> VerticesFacesNumpy:
    """Run a chain of boolean operations entirely in C++ without round-tripping intermediates.

    Computes ``result = meshes[0]; result = result OP_i meshes[i+1]`` for each
    operation in order. The full collection of input meshes is sent to C++ in a
    single call; intermediate meshes never leave C++; only the final ``(V, F)``
    is returned to Python.

    Parameters
    ----------
    meshes : iterable of (V, F)
        Triangle meshes. Length must be ``len(operations) + 1``.
    operations : iterable of {"union", "difference", "intersection", "xor"}
        Per-step operation. ``"difference"`` is ``result - meshes[i+1]``.
        ``"xor"`` is the symmetric difference.
    hybrid : bool, default False
        If ``False``, runs the chain in CGAL's
        ``Exact_predicates_exact_constructions_kernel`` (EPECK). Constructions
        are lazy-exact, so the chain handles geometrically degenerate input —
        e.g., three cylinders meeting at the origin — without any shifts.

        If ``True``, runs on an EPICK ``Surface_mesh`` augmented with an EPECK
        vertex property map passed to corefinement via
        ``parameters::vertex_point_map()`` — the pattern from CGAL's
        "consecutive boolean operations with exact point maps" example.
        Storage stays at native double precision while every intersection
        vertex is constructed exactly: same robustness as full EPECK without
        lazy-exact storage cost.

    Returns
    -------
    (V, F) : VerticesFacesNumpy
        The final mesh.
    """
    Vs: list[np.ndarray] = []
    Fs: list[np.ndarray] = []
    v_counts: list[int] = []
    f_counts: list[int] = []
    for mesh in meshes:
        V, F = _checked_boolean_mesh(mesh)
        Vs.append(V)
        Fs.append(F)
        v_counts.append(int(V.shape[0]))
        f_counts.append(int(F.shape[0]))

    op_codes: list[int] = []
    for op in operations:
        if op not in _OP_CODES:
            raise ValueError(f"unknown operation {op!r}; must be one of {sorted(_OP_CODES)}")
        op_codes.append(_OP_CODES[op])

    if len(op_codes) + 1 != len(Vs):
        raise ValueError("len(operations) must equal len(meshes) - 1")
    if sum(v_counts) > _INT32_INDEX_LIMIT or sum(f_counts) > _INT32_INDEX_LIMIT:
        raise ValueError("Combined mesh exceeds int32 indexing")

    if 0 in f_counts:
        source_ids, op_codes = _nonempty_chain_plan(f_counts, op_codes)
        if len(source_ids) < 2:
            return _copy_boolean_mesh(list(zip(Vs, Fs)), source_ids[0] if source_ids else None)
        Vs, Fs = [Vs[i] for i in source_ids], [Fs[i] for i in source_ids]
        v_counts, f_counts = [v_counts[i] for i in source_ids], [f_counts[i] for i in source_ids]

    # Concatenate all meshes into single V and F arrays. Face indices stay
    # mesh-local; the per-mesh row counts tell C++ where each mesh starts.
    # This is the entire Python -> C++ marshalling for the chain.
    V_flat = np.vstack(Vs) if Vs else np.zeros((0, 3), dtype=np.float64)
    F_flat = np.vstack(Fs) if Fs else np.zeros((0, 3), dtype=np.int32)

    if hybrid:
        return _booleans.boolean_chain_hybrid(V_flat, F_flat, v_counts, f_counts, op_codes)
    return _booleans.boolean_chain(V_flat, F_flat, v_counts, f_counts, op_codes)


def boolean_chain_with_face_source(
    meshes: Iterable[VerticesFaces],
    operations: Iterable[Literal["union", "difference", "intersection"]],
    hybrid: bool = False,
) -> VerticesFacesSourceNumpy:
    """Boolean chain that also tracks, for every output face, which input mesh
    and which input face produced it. Returns ``(V, F, S)`` where ``S[i] =
    [mesh_id, face_id]``. ``mesh_id`` is the position of the source mesh in
    ``meshes`` and ``face_id`` is its row in that mesh's input face array.

    Tracking is done via a CGAL corefinement visitor that propagates per-face
    tags through subface creations and face copies — the technique used in
    the Cockroach project for CGAL face-color tracking through booleans.

    See :func:`boolean_chain` for the meaning of the ``hybrid`` flag.

    ``"xor"`` is not supported here.
    """
    Vs: list[np.ndarray] = []
    Fs: list[np.ndarray] = []
    v_counts: list[int] = []
    f_counts: list[int] = []
    for mesh in meshes:
        V, F = _checked_boolean_mesh(mesh)
        Vs.append(V)
        Fs.append(F)
        v_counts.append(int(V.shape[0]))
        f_counts.append(int(F.shape[0]))

    op_codes: list[int] = []
    for op in operations:
        if op == "xor":
            raise ValueError("xor is not supported by boolean_chain_with_face_source")
        if op not in _OP_CODES:
            raise ValueError(f"unknown operation {op!r}; must be one of union/difference/intersection")
        op_codes.append(_OP_CODES[op])

    if len(op_codes) + 1 != len(Vs):
        raise ValueError("len(operations) must equal len(meshes) - 1")
    if sum(v_counts) > _INT32_INDEX_LIMIT or sum(f_counts) > _INT32_INDEX_LIMIT:
        raise ValueError("Combined mesh exceeds int32 indexing")

    source_ids = None
    if 0 in f_counts:
        source_ids, op_codes = _nonempty_chain_plan(f_counts, op_codes)
        if len(source_ids) < 2:
            source = source_ids[0] if source_ids else None
            V, F = _copy_boolean_mesh(list(zip(Vs, Fs)), source)
            return V, F, _identity_source(F, source)
        Vs, Fs = [Vs[i] for i in source_ids], [Fs[i] for i in source_ids]
        v_counts, f_counts = [v_counts[i] for i in source_ids], [f_counts[i] for i in source_ids]

    V_flat = np.vstack(Vs) if Vs else np.zeros((0, 3), dtype=np.float64)
    F_flat = np.vstack(Fs) if Fs else np.zeros((0, 3), dtype=np.int32)

    if hybrid:
        V, F, S = _booleans.boolean_chain_with_face_source_hybrid(V_flat, F_flat, v_counts, f_counts, op_codes)
    else:
        V, F, S = _booleans.boolean_chain_with_face_source(V_flat, F_flat, v_counts, f_counts, op_codes)
    if source_ids is not None:
        S = S.copy()
        valid = (S[:, 0] >= 0) & (S[:, 0] < len(source_ids))
        S[valid, 0] = np.asarray(source_ids, dtype=np.int32)[S[valid, 0]]
    return V, F, S


def split_by_source(
    V: np.ndarray,
    F: np.ndarray,
    S: np.ndarray,
) -> dict[int, tuple[np.ndarray, np.ndarray]]:
    """Split a face-source-tagged boolean result into one mesh per source.

    Given ``(V, F, S)`` from :func:`boolean_chain_with_face_source`, returns a
    dict mapping each ``mesh_id`` present in ``S[:, 0]`` to its own
    ``(V_sub, F_sub)`` pair. ``V_sub`` contains only the vertices referenced
    by that submesh's faces and ``F_sub`` is reindexed accordingly.

    Note: vertices on the boundary between two source regions are duplicated
    across the resulting submeshes (each submesh gets its own copy), so the
    submeshes are no longer connected at cut boundaries. The original ``(V,
    F, S)`` remains the canonical output — use this helper only when a
    per-source mesh layout is convenient (e.g. assigning a single colour or
    material to a viewer scene object).
    """
    V = np.asarray(V)
    F = np.asarray(F)
    S = np.asarray(S)

    out: dict[int, tuple[np.ndarray, np.ndarray]] = {}
    for mesh_id in np.unique(S[:, 0]):
        face_mask = S[:, 0] == mesh_id
        F_sub = F[face_mask]
        used = np.unique(F_sub.reshape(-1))
        remap = np.full(V.shape[0], -1, dtype=np.int64)
        remap[used] = np.arange(used.shape[0])
        out[int(mesh_id)] = (V[used], remap[F_sub].astype(F.dtype))
    return out


def boolean_difference_mesh_meshes(A: VerticesFaces, Bs: Iterable[VerticesFaces]) -> VerticesFacesNumpy:
    """Subtract many meshes from A in a single corefinement.

    Sequential `A = A - B_i` chains accumulate subdivision and round-off, which can
    crash CGAL's corefinement on long sequences (see CGAL issue #9282). Merging the
    cutters into one disjoint operand and doing a single difference avoids that.

    The cutters in `Bs` should not overlap each other; if they do, merge them first
    via `boolean_union_mesh_mesh` and pass the union as a single operand.
    """
    B = _concat_meshes(Bs)
    return _boolean(A, B, "difference")


def corefine_meshes(A: VerticesFaces, B: VerticesFaces) -> tuple[VerticesFacesNumpy, VerticesFacesNumpy]:
    """沿两份三角网格的相交处共同细化，不裁掉或封闭任一表面。

    参数:
        A: 第一份非空三角网格的 (顶点, 面)。
        B: 第二份非空三角网格的 (顶点, 面)。

    返回:
        保持输入次序的两份独立 (顶点, 面) 数组，原输入不修改。
        接受开放和闭合流形；不保留输入面行号或翻译属性。

    异常:
        ValueError: 输入非流形、存在自交或数组无效。
        RuntimeError: 无法以 float64 保存有效细化结果。
    """
    VA, FA = _checked_boolean_mesh(A)
    VB, FB = _checked_boolean_mesh(B)
    return _booleans.corefine_meshes(VA, FA, VB, FB)


def boolean_mesh_mesh_multi(
    A: VerticesFaces, B: VerticesFaces, *, operations: Iterable[str],
) -> dict[str, VerticesFacesNumpy | None]:
    """一次共细化计算所选网格布尔运算，不修改输入数组。

    参数:
        A: 第一份闭合、无自交并具有一致体积朝向的非空三角网格。
        B: 第二份闭合、无自交并具有一致体积朝向的非空三角网格。
        operations: 非空且不重复的运算序列。支持 union、intersection、
            difference（A−B）和 reverse_difference（B−A）。

    返回:
        按请求顺序返回字典。未请求的键不存在；原生无法产生流形结果时，
        对应值为 None；成功但结果为空时返回两份形状为 (0, 3) 的数组。

    异常:
        ValueError: 输入网格或操作无效。
        RuntimeError: 原生错误，或精确结果转换至 float64 后不能保留有效拓扑。
    """
    if isinstance(operations, str):
        raise ValueError("operations must be an iterable of distinct operation names")
    names = tuple(operations)
    slots = {"union": 0, "intersection": 1, "difference": 2, "reverse_difference": 3}
    if not names or any(not isinstance(name, str) or name not in slots for name in names):
        raise ValueError("Expected supported Boolean operation names")
    if len(names) != len(set(names)):
        raise ValueError("Expected distinct Boolean operation names")
    VA, FA = _checked_boolean_mesh(A)
    VB, FB = _checked_boolean_mesh(B)
    outputs = _booleans.boolean_multi(VA, FA, VB, FB, sum(1 << slots[name] for name in names))
    return {name: outputs[slots[name]] for name in names}


def _refine_constraint_rows(edges):
    if edges is None:
        return np.empty((0, 2),dtype=np.int32)
    rows=np.asarray(edges)
    if (rows.ndim!=2 or rows.shape[1]!=2 or rows.dtype.kind not in "iu"
            or (rows.size and (rows.min()<0 or rows.max()>np.iinfo(np.int32).max))):
        raise ValueError("Constraint edges must be an (N, 2) integer array of vertex indices")
    return np.asarray(rows,dtype=np.int32,order="C")


def corefine_mesh_constraints(A, B, *, first_edges=None, second_edges=None, refine="both"):
    """原生共细化两份三角网格，返回各自 (vertices, faces, constrained_edges)。

    refine 可选 both、first 或 second。未细化侧保持原数组索引及原约束，
    细化侧标记原约束产生的子边及网格公共交线。输入不改写。
    """
    from sindre_cgal import _mesh_refinement_modes

    modes={"both":0,"first":1,"second":2}
    if not isinstance(refine,str) or refine not in modes:
        raise ValueError("refine must be both, first or second")
    return _mesh_refinement_modes.corefine(
        *_checked_boolean_mesh(A), *_checked_boolean_mesh(B),
        _refine_constraint_rows(first_edges), _refine_constraint_rows(second_edges), modes[refine],
    )


def boolean_mesh_mesh_soup(A, B, *, operations=("union", "intersection", "difference", "reverse_difference")):
    """一次原生共细化返回所选的布尔结果及流形状态。

    每项含 vertices、faces、manifold。合法空结果的 manifold 为真；
    非流形时返回由 CGAL 访问器直接生成的三角面集合，而非空网格或虚假成功。
    输入须为有效非空的定向体边界，不修改输入。
    """
    from sindre_cgal import _mesh_refinement_modes

    names=("union","intersection","difference","reverse_difference")
    if isinstance(operations,str):
        operations=(operations,)
    wanted=tuple(operations)
    if not wanted or any(x not in names for x in wanted) or len(wanted)!=len(set(wanted)):
        raise ValueError("Expected distinct native Boolean output modes")
    flags=sum(1<<names.index(x) for x in wanted)
    result=_mesh_refinement_modes.boolean_soup(*_checked_boolean_mesh(A), *_checked_boolean_mesh(B), flags)
    return {
        x:dict(zip(("manifold","vertices","faces"),result[names.index(x)]))
        for x in wanted
    }
