"""用于 CGAL/GLPK 隔离调用的内部子进程入口。"""

import json
import sys
from pathlib import Path

import numpy as np


def _main(source, result, status):
    """只有完整且成功的重建才以退出码 0 发布结果。"""
    from compas_cgal import _polygonal_reconstruction

    def fail(kind, exception):
        status.write_text(json.dumps({"kind": kind, "message": str(exception)}), encoding="utf-8")
        return 2

    with np.load(source, allow_pickle=False) as inputs:
        try:
            vertices, offsets, indices = _polygonal_reconstruction.reconstruct(
                inputs["points"], inputs["normals"], inputs["labels"]
            )
        except ValueError as error:
            return fail("invalid", error)
        except OverflowError as error:
            return fail("overflow", error)
        except RuntimeError as error:
            return fail("solver", error)
    temporary = result.with_suffix(".tmp.npz")
    np.savez(temporary, vertices=vertices, offsets=offsets, indices=indices)
    temporary.replace(result)
    return 0


if __name__ == "__main__":
    sys.exit(_main(*(Path(argument) for argument in sys.argv[1:])))
