"""子进程内部执行、验算并原子发布 CGAL KSP 结果。"""

import json
from collections import Counter
from pathlib import Path

import numpy as np

from compas_cgal.kinetic_partition import KineticPartition


def _check_partition(result, input_vertices, number_of_patches, dilation):
    """逐面验算索引、方向和平面性；逐体校验边界与正体积。"""
    v, flat, off, adj, provenance, initial, centers, volumes = result
    if (
        v.ndim != 2
        or v.shape[1] != 3
        or not 4 <= len(v) <= 400000
        or centers.ndim != 2
        or centers.shape[1] != 3
        or not 1 <= len(centers) <= 10000
        or volumes.shape != (len(centers),)
        or adj.ndim != 2
        or adj.shape[1] != 2
        or not 4 <= len(adj) <= 50000
        or provenance.shape != (len(adj),)
        or initial.shape != (len(adj),)
        or off.shape != (len(adj) + 1,)
        or flat.ndim != 1
        or not 12 <= len(flat) <= 400000
        or any(a.dtype != np.int32 for a in (flat, off, adj, provenance))
        or initial.dtype != np.bool_
        or not all(np.isfinite(a).all() for a in (v, centers, volumes))
        or not (volumes > 0).all()
        or off[0] != 0
        or off[-1] != len(flat)
        or not (np.diff(off.astype(np.int64)) >= 3).all()
        or not np.array_equal(np.unique(flat), np.arange(len(v)))
        or not ((0 <= adj[:, 0]) & (adj[:, 0] < len(centers))).all()
        or not ((-1 <= adj[:, 1]) & (adj[:, 1] < len(centers))).all()
        or (adj[:, 0] == adj[:, 1]).any()
        or not ((-6 <= provenance) & (provenance < number_of_patches)).all()
        or not np.array_equal(adj[:, 1] == -1, provenance < 0)
        or (initial & (provenance < 0)).any()
    ):
        raise RuntimeError("Invalid kinetic cell/facet output arrays")

    # 围绕输入中点归一化，避免坐标平移和体积量纲放大误差。
    lo0, hi0 = input_vertices.min(axis=0), input_vertices.max(axis=0)
    mid = lo0 * 0.5 + hi0 * 0.5
    scale = np.max(np.abs(input_vertices - mid))
    if not np.isfinite(scale) or not scale > 0:
        raise RuntimeError("Invalid kinetic normalization")
    v = (v - mid) / scale
    centers = (centers - mid) / scale
    checked_volumes = ((volumes / scale) / scale) / scale
    lo, hi = v.min(axis=0), v.max(axis=0)
    expected_lo = ((lo0 - mid) / scale) * dilation
    expected_hi = ((hi0 - mid) / scale) * dilation
    if not np.allclose(lo, expected_lo, rtol=0, atol=1e-9) or not np.allclose(hi, expected_hi, rtol=0, atol=1e-9):
        raise RuntimeError("Kinetic bounds disagree with the requested dilated bounding box")
    extent = hi - lo
    bbox_volume = extent.prod()
    if not np.isfinite(bbox_volume) or bbox_volume <= 0 or not np.all((centers > lo) & (centers < hi)):
        raise RuntimeError("Invalid kinetic bounding box/centers")
    bound_planes = [None, (2, lo[2]), (1, lo[1]), (0, hi[0]), (1, hi[1]), (0, lo[0]), (2, hi[2])]
    incidence = [Counter() for _ in centers]
    balance = [Counter() for _ in centers]
    direct_volumes = np.zeros(len(centers))
    face_counts = np.zeros(len(centers), dtype=np.int32)
    for i, (a, b) in enumerate(adj):
        ring = flat[off[i] : off[i + 1]]
        if len(np.unique(ring)) != len(ring):
            raise RuntimeError("Repeated vertex in kinetic facet")
        p = v[ring]
        if b < 0:
            axis, value = bound_planes[-provenance[i]]
            if not np.allclose(p[:, axis], value, rtol=0, atol=1e-9):
                raise RuntimeError("Kinetic boundary facet lineage disagrees with bounding box")
        vectors = np.cross(p[1:-1] - p[0], p[2:] - p[0])
        normal = vectors.sum(axis=0)
        length = np.linalg.norm(normal)
        if not np.isfinite(length) or not length > 0:
            raise RuntimeError("Kinetic facet has no stable geometric normal")
        unit = normal / length
        if np.max(np.abs((p - p[0]) @ unit)) > 1e-9 or np.any(vectors @ unit < -1e-11 * length):
            raise RuntimeError("Kinetic facet is nonplanar or its fan reverses")
        edges = np.roll(p, -1, axis=0) - p
        if (np.cross(edges, np.roll(edges, -1, axis=0)) @ unit < -1e-11 * length).any():
            raise RuntimeError("Nonconvex kinetic facet")
        for cell, sign in ((a, 1), (b, -1)):
            if cell < 0:
                continue
            face_counts[cell] += 1
            for m, n in zip(ring, np.roll(ring, -1)):
                key = (min(m, n), max(m, n))
                incidence[cell][key] += 1
                balance[cell][key] += sign if m < n else -sign
            pyramidal_volume = sign * np.dot(p[0] - centers[cell], normal) / 6
            if not pyramidal_volume > 0:
                raise RuntimeError("Kinetic facet does not orient out of its incident cell")
            direct_volumes[cell] += pyramidal_volume
    if any(set(edges.values()) != {2} or any(net.values()) for edges, net in zip(incidence, balance)):
        raise RuntimeError("Kinetic cell has missing, repeated or inconsistently oriented edges")
    for cell_id, edges in enumerate(incidence):
        if len({v for edge in edges for v in edge}) - len(edges) + face_counts[cell_id] != 2:
            raise RuntimeError("Kinetic cell shell Euler characteristic is not two")
    if not np.allclose(checked_volumes, direct_volumes, rtol=1e-8, atol=0):
        raise RuntimeError("Kinetic cell volume disagrees with its rounded facets")
    if not np.isclose(checked_volumes.sum(), bbox_volume, rtol=1e-8, atol=0):
        raise RuntimeError("Kinetic volume sum disagrees with the bounding box")


def main(source, result, status):
    """只有完成原生计算、逐面逐体检查的输出才允许消费。"""
    try:
        import resource

        resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    except ImportError:
        pass
    from compas_cgal import _kinetic_space_partition

    def fail(kind, error):
        Path(status).write_text(json.dumps({"kind": kind, "message": str(error)}), encoding="utf-8")
        return 2

    with np.load(source, allow_pickle=False) as inputs:
        vertices, cuts = inputs["vertices"], inputs["cuts"]
        try:
            raw = _kinetic_space_partition.partition(
                vertices,
                inputs["indices"],
                cuts,
                inputs["intersections"].item(),
                inputs["dilation"].item(),
                inputs["tolerance"].item(),
            )
        except _kinetic_space_partition.InvalidTopology as error:
            return fail("topology", error)
        except ValueError as error:
            return fail("input", error)
        except (RuntimeError, OverflowError) as error:
            return fail("partition", error)
        if not np.isin(raw[5], [0, 1]).all():
            return fail("partition", "Kinetic initial-face flags are inconsistent")
        converted = KineticPartition(*raw[:5], raw[5].astype(bool), *raw[6:])
        try:
            _check_partition(converted, vertices, len(cuts) - 1, inputs["dilation"].item())
        except RuntimeError as error:
            return fail("partition", error)
    target = Path(result)
    temporary = target.with_suffix(".tmp.npz")
    np.savez(temporary, **converted._asdict())
    temporary.replace(target)
    return 0
