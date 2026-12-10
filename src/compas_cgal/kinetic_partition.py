"""仅实验：在隔离子进程内运行 CGAL 原生三维动态空间分区。"""

import json
import numbers
import os
import subprocess
import sys
import tempfile
from importlib.util import find_spec
from operator import index
from pathlib import Path
from typing import NamedTuple
from zipfile import BadZipFile

import numpy as np


class KineticPartitionError(RuntimeError):
    """原生子进程异常或输出不满足分区合同。"""


class KineticPartitionInvalidTopology(KineticPartitionError):
    """CGAL 拒绝无效内部面；整个分区被丢弃。"""


class KineticPartitionTimeout(TimeoutError):
    """原生子进程超过时限并被终止，没有有效输出。"""


class KineticPartition(NamedTuple):
    """多边形共享面、相邻单元、输入片来源及正体积。"""

    vertices: np.ndarray
    face_indices: np.ndarray
    face_offsets: np.ndarray
    face_cells: np.ndarray
    face_sources: np.ndarray
    initial_faces: np.ndarray
    cell_centers: np.ndarray
    cell_volumes: np.ndarray


def partition_planar_patches(
    vertices,
    patches,
    *,
    intersections=1,
    bbox_dilation=1.1,
    planarity_tolerance=1e-6,
    timeout_seconds=30,
):
    """实验性原生 KSP 分区：平面片驱动的轴对齐包围盒多单元分解。

    1–64 个近共面片以索引指定，每片至少三点，总索引至多 32000，
    不要求环顺序。vertices 为 3–10000 行 (N,3) 实数，不能有未使用点。
    CGAL 拟合支持平面并取片内凸包，同一平面上的点组须预先合并。
    容差以最大半边长为单位。intersections 为 1–16，bbox_dilation
    为 (1,4]，不启用八叉树分区。不是 Kinetic_surface_reconstruction。

    第 i 面的顶点由 face_offsets 切分 face_indices；方向由
    face_cells[i,0] 指向 face_cells[i,1]，后者 -1 为外部。非负
    face_sources 为原始片行号；-1/-2/-3/-4/-5/-6 为
    zmin/ymin/xmax/ymax/xmin/zmax。initial_faces 标记原始片所占面。
    cell_volumes 使用原坐标单位的三次方。

    一个已定位的原生无效面路径会在访问空面前报
    KineticPartitionInvalidTopology；不修补拓扑或回退算法。
    其他原生失败抛出 KineticPartitionError，仍保持进程隔离；超时终止并
    回收子进程，抛出 KineticPartitionTimeout，不返回部分结果。
    timeout_seconds 为 (0,600]，包含子进程内原生运行和验算，不含
    外部进程启动的操作系统等待和有限输入序列化。此接口不限制原生内存。
    """
    if isinstance(timeout_seconds, (bool, np.bool_)) or not isinstance(timeout_seconds, numbers.Real) or not 0 < timeout_seconds <= 600:
        raise ValueError("timeout_seconds must be finite and in (0, 600]")
    try:
        k = index(intersections)
    except TypeError as error:
        raise ValueError("Invalid kinetic budget") from error
    dilation, tolerance = float(bbox_dilation), float(planarity_tolerance)
    if isinstance(intersections, (bool, np.bool_)) or not 1 <= k <= 16 or not 1 < dilation <= 4 or not 0 < tolerance <= 0.05:
        raise ValueError("Invalid kinetic budget, bbox dilation or relative patch tolerance")

    raw = np.asarray(vertices)
    if raw.ndim != 2 or raw.shape[1] != 3 or not 3 <= len(raw) <= 10000 or raw.dtype.kind not in "fiu":
        raise ValueError("Expected 3 to 10000 rows of real (N,3) kinetic vertices")
    v = np.asarray(raw, dtype=np.float64, order="C")
    if not np.isfinite(v).all():
        raise ValueError("Expected finite kinetic vertices")
    blocks, cuts = [], [0]
    for face in patches:
        ids = np.asarray(face)
        if ids.ndim != 1 or len(ids) < 3 or ids.dtype.kind not in "iu":
            raise ValueError("Expected at least three integer indices per kinetic patch")
        if ids.min() < 0 or ids.max() >= len(v):
            raise ValueError("Kinetic patch index out of range")
        if len(blocks) >= 64 or cuts[-1] + len(ids) > 32000:
            raise ValueError("Kinetic patch count or index count exceeds experimental bounds")
        blocks.append(np.asarray(ids, dtype=np.int32))
        cuts.append(cuts[-1] + len(ids))
    if not blocks:
        raise ValueError("Expected one or more kinetic input patches")
    if find_spec("compas_cgal._kinetic_space_partition") is None:
        raise ImportError("Kinetic partition requires an opt-in experimental build")

    # 使用独立工作目录，连原生错误诊断文件也不会落在用户工作区。
    package_root = str(Path(__file__).resolve().parent.parent)
    launcher = "import sys; sys.path.insert(0, sys.argv.pop(1)); from compas_cgal._kinetic_partition_worker import main; sys.exit(main(*sys.argv[1:]))"
    with tempfile.TemporaryDirectory(prefix="sindre-cgal-ksp-") as location:
        work = Path(location)
        source = work / "input.npz"
        result = work / "result.npz"
        status_file = work / "status.json"
        np.savez(
            source,
            vertices=v,
            indices=np.concatenate(blocks),
            cuts=np.asarray(cuts, dtype=np.int32),
            intersections=k,
            dilation=dilation,
            tolerance=tolerance,
        )
        try:
            done = subprocess.run(
                [sys.executable, "-c", launcher, package_root, str(source), str(result), str(status_file)],
                cwd=work,
                stdin=subprocess.DEVNULL,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
                check=False,
                timeout=float(timeout_seconds),
            )
        except subprocess.TimeoutExpired as error:
            raise KineticPartitionTimeout(f"Kinetic partition timed out after {timeout_seconds:g} seconds") from error
        if done.returncode == 2 and status_file.is_file():
            status = json.loads(status_file.read_text(encoding="utf-8"))
            if status["kind"] == "input":
                raise ValueError(status["message"])
            if status["kind"] == "topology":
                raise KineticPartitionInvalidTopology(status["message"])
            raise KineticPartitionError(status["message"])
        if done.returncode != 0 or not result.is_file():
            code = done.returncode
            detail = f"signal {-code}" if code < 0 and os.name == "posix" else f"exit code {code}"
            raise KineticPartitionError(f"Native kinetic worker failed ({detail}); no geometry returned")
        if result.stat().st_size > 32 * 1024**2:
            raise KineticPartitionError("Kinetic output archive exceeds experimental bounds")
        try:
            with np.load(result, allow_pickle=False) as data:
                return KineticPartition(*(data[name] for name in KineticPartition._fields))
        except (ValueError, OSError, KeyError, BadZipFile) as error:
            raise KineticPartitionError("Invalid kinetic output archive; no geometry returned") from error
