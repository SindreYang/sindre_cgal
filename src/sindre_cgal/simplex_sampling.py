"""三角面及四面体中的面积/体积加权采样。"""

from operator import index

import numpy as np


def _sample(vertices, cells, count, seed, tetra):
    from sindre_cgal import _simplex_sampling

    v = np.asarray(vertices, dtype=np.float64, order="C")
    c = np.asarray(cells)
    max_i32 = np.iinfo(np.int32).max
    arity = 4 if tetra else 3
    dimensions = (3,) if tetra else (2, 3)
    if v.ndim != 2 or v.shape[1] not in dimensions or len(v) > max_i32:
        raise ValueError("Invalid simplex vertex array shape")
    if c.ndim != 2 or c.shape[1] != arity or len(c) > max_i32 or c.dtype.kind not in "iu":
        raise ValueError(f"Expected integer simplex indices of shape (N,{arity})")
    if c.size and (c.min() < 0 or c.max() >= len(v)):
        raise ValueError("Simplex index out of range")
    n, rng = index(count), index(seed)
    if (isinstance(count, (bool, np.bool_)) or isinstance(seed, (bool, np.bool_))
            or not 0 <= n <= max_i32 or not 0 <= rng <= np.iinfo(np.uint32).max):
        raise ValueError("Expected a nonnegative int32 count and a uint32 seed")
    return _simplex_sampling.sample(v, np.asarray(c, dtype=np.int32, order="C"), n, rng, tetra)


def sample_triangle_mesh(vertices, faces, count, *, seed=0):
    """按面积在二维三角形或三维三角面上均匀、有放回地采样。

    输入有限 (N,2)/(N,3) 顶点和 (M,3) 整数面索引，返回 (points, face_ids)。
    face_ids 是原始面行号；面重叠或重复时分别计量，不要求流形或连通。
    退化面或不可表示的相对权重量级报错。count=0 可传空面。
    seed 控制本地随机序列，同一构建中相同输入和 seed 可复现。
    """
    return _sample(vertices, faces, count, seed, False)


def sample_tetrahedral_mesh(vertices, tetrahedra, count, *, seed=0):
    """按绝对体积在四面体内均匀、有放回地采样。

    输入有限 (N,3) 顶点和 (M,4) 整数四面体索引，返回 (points, cell_ids)。
    cell_ids 是原始单元行号，单元绕序不影响体积。重叠或重复单元分别计量。
    退化单元或不可表示的相对权重量级报错。count=0 可传空单元。
    """
    return _sample(vertices, tetrahedra, count, seed, True)


def _sample_indexed(vertices, indices, count, seed, arity, symbol):
    from sindre_cgal import _generator_indexed_geometry
    from sindre_cgal.point_generators import _coordinates
    from sindre_cgal.point_generators import _count
    from sindre_cgal.point_generators import _seed

    p = _coordinates(vertices, 3)
    cells = np.asarray(indices)
    if cells.ndim != 2 or cells.shape[1] != arity or cells.dtype.kind not in "iu":
        raise ValueError("Expected geometry indices of the required arity")
    if cells.size and (cells.min() < 0 or cells.max() >= min(len(p), np.iinfo(np.int32).max)):
        raise ValueError("Index out of range")
    return getattr(_generator_indexed_geometry, symbol)(
        p, np.asarray(cells, dtype=np.int32, order="C"), _count(count), _seed(seed)
    )


def sample_triangle_soup(vertices, triangles, count, *, seed=0):
    """CGAL 原生按面积从三角汤取点。保留重复三角计量，不返回面号。"""
    return _sample_indexed(vertices, triangles, count, seed, 3, "triangle_soup")


def sample_graph_edges(vertices, edges, count, *, seed=0):
    """CGAL 原生按边长在三维图边上取点。"""
    return _sample_indexed(vertices, edges, count, seed, 2, "graph_edges")


def sample_tetrahedral_mesh_boundary(vertices, tetrahedra, count, *, seed=0):
    """CGAL 原生按面积取四面体体网格外边界，剔除双侧共享面。

    只验证拓扑共享面关联与单元定向，不自动重四面体化，不修补互相穿插的网格。
    """
    return _sample_indexed(vertices, tetrahedra, count, seed, 4, "tet_boundary")
