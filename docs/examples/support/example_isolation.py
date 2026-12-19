"""在隔离进程中并行计算两个三角形面积。"""

import numpy as np

from sindre_cgal.isolation import IsolatedAlgorithmPool


def main():
    """隔离调用必须在主入口中启动。"""
    vertices = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0]])
    faces = np.array([[0, 1, 2]], dtype=np.int32)
    # 以「模块:函数」指定子进程中加载的公开入口。
    target = "sindre_cgal.measure:mesh_area"
    with IsolatedAlgorithmPool(max_workers=2) as pool:
        first = pool.submit(target, (vertices, faces))
        second = pool.submit(target, (vertices * 2, faces))
        np.testing.assert_allclose([first.result(), second.result()], [0.5, 2.0])

    print("在隔离进程中并行计算两个三角形面积：验证通过")


if __name__ == "__main__":
    main()
