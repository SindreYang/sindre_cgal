"""在有限时的独立进程内运行 CGAL 原生多边形重建。"""

import json
import math
import numbers
import subprocess
import sys
import tempfile
from importlib.util import find_spec
from pathlib import Path

import numpy as np


class PolygonalReconstructionError(RuntimeError):
    """CGAL/GLPK 未成功输出有效的完整多边形表面。"""


class PolygonalReconstructionTimeout(TimeoutError):
    """重建子进程超时，未返回任何几何。"""


def reconstruct_polygonal_surface(points, normals, plane_labels, *, timeout_seconds=60.0):
    """重建闭合多边形表面，返回顶点与面环的稀疏索引。

    输入为有限的 (N,3) 坐标和法向，(N,) int32 平面标签。-1 表示
    不参与拟合，非负标签可任意编号；每组须有不共线的样本。
    仅支持 4–24 个平面、12–200000 个输入点。CGAL 使用固定默认权重，
    由真实 GLPK 混合整数规划选择面。结果不是中间候选面。
    内部按最大轴跨度统一缩放，CGAL 原生容差在该归一化空间生效。

    返回 (vertices, face_offsets, face_indices)，每面保留原生环。
    只验证拓扑闭合，不保证方向、自交或误差阈值。可选原生扩展
    须在构建时开启；缺失时抛出 ImportError，不回退到其他重建。
    timeout_seconds 限制独立进程（包含运行时启动及候选生成）的等待
    时间，取值 (0, 600]；操作系统启动进程本身及有限输入序列化不计。
    超时直接终止并回收进程，抛出 PolygonalReconstructionTimeout。
    其他原生失败抛出 PolygonalReconstructionError，不接受部分结果。
    """
    if (
        isinstance(timeout_seconds, (bool, np.bool_))
        or not isinstance(timeout_seconds, numbers.Real)
        or not math.isfinite(timeout_seconds)
        or not 0 < timeout_seconds <= 600
    ):
        raise ValueError("timeout_seconds must be finite and in (0, 600]")
    timeout = float(timeout_seconds)

    p = np.asarray(points)
    n = np.asarray(normals)
    ids = np.asarray(plane_labels)
    if (
        p.ndim != 2 or p.shape[1] != 3 or n.shape != p.shape
        or not 12 <= p.shape[0] <= 200000 or p.dtype.kind not in "fiu" or n.dtype.kind not in "fiu"
    ):
        raise ValueError("Expected 12 to 200000 rows of real (N,3) points and normals")
    if ids.shape != (p.shape[0],) or ids.dtype.kind not in "iu" or (ids < -1).any() or (ids > np.iinfo(np.int32).max).any():
        raise ValueError("Expected one int32 plane label per point (>= -1)")
    p = np.asarray(p, dtype=np.float64, order="C")
    n = np.asarray(n, dtype=np.float64, order="C")
    if not np.isfinite(p).all() or not np.isfinite(n).all():
        raise ValueError("Expected finite points and normals")
    if find_spec("compas_cgal._polygonal_reconstruction") is None:
        raise ImportError("Polygonal reconstruction requires an opt-in GLPK-enabled build")

    # 私有临时目录确保输入独立；仅在工作进程成功退出后读取已完整落盘的结果。
    with tempfile.TemporaryDirectory(prefix="sindre-cgal-psr-") as path:
        work = Path(path)
        source = work / "input.npz"
        result = work / "result.npz"
        status_path = work / "status.json"
        np.savez(source, points=p, normals=n, labels=np.asarray(ids, dtype=np.int32, order="C"))
        try:
            completed = subprocess.run(
                [sys.executable, "-m", "compas_cgal._polygonal_reconstruction_worker", str(source), str(result), str(status_path)],
                stdin=subprocess.DEVNULL,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
                check=False,
                timeout=timeout,
            )
        except subprocess.TimeoutExpired as error:
            raise PolygonalReconstructionTimeout(f"Polygonal reconstruction timed out after {timeout:g} seconds") from error
        if completed.returncode == 2 and status_path.is_file():
            status = json.loads(status_path.read_text(encoding="utf-8"))
            if status["kind"] == "invalid":
                raise ValueError(status["message"])
            if status["kind"] == "overflow":
                raise OverflowError(status["message"])
            raise PolygonalReconstructionError(status["message"])
        if completed.returncode != 0 or not result.is_file():
            raise PolygonalReconstructionError(f"Reconstruction worker failed (exit code {completed.returncode})")
        with np.load(result, allow_pickle=False) as mesh:
            return mesh["vertices"], mesh["offsets"], mesh["indices"]
