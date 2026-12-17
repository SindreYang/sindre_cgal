"""规则格点标量场等值面。"""
import numpy as np


def _output_controls(method,quads,triangulation,constrain_to_cell):
    methods={"marching_cubes":0,"topological_marching_cubes":1,"dual_contouring":2}
    if not isinstance(method,str) or method not in methods:
        raise ValueError("Unknown isosurfacing method")
    if not isinstance(quads,(bool,np.bool_)) or not isinstance(constrain_to_cell,(bool,np.bool_)):
        raise TypeError("quads and constrain_to_cell must be bool")
    if triangulation not in ("diagonal","native"):
        raise ValueError("Expected diagonal or native triangulation")
    if method!="dual_contouring" and (quads or triangulation=="native" or not constrain_to_cell):
        raise ValueError("These options apply only to Dual Contouring")
    if quads and triangulation=="native":
        raise ValueError("Native triangulation and quad output are mutually exclusive")
    return methods[method],triangulation=="native",bool(constrain_to_cell)


def get_grid_isosurface(values, level=0.0, *, origin=(0, 0, 0), spacing=(1, 1, 1),
                        method="topological_marching_cubes", quads=False,
                        triangulation="diagonal", constrain_to_cell=True):
    """返回 (vertices, faces)：标量 values[i,j,k] 位于 origin+spacing*(i,j,k)。

    支持 marching_cubes、topological_marching_cubes、dual_contouring。
    仅 dual_contouring 可用 quads=True。场穿出采样域时不补边界。
    Dual Contouring 默认约束顶点在网格单元内，并按原四边形对角线拆三角。
    triangulation="native" 则用 CGAL 的加入交点三角化；不与四边形同时用。
    constrain_to_cell=False 允许顶点出格，可能自相交。
    返回的多边形不保证任意输入均为流形；退化多边形抛异常。
    """
    from sindre_cgal import _grid_isosurface

    m,t,c=_output_controls(method,quads,triangulation,constrain_to_cell)
    grid = np.asarray(values, dtype=np.float64, order="C")
    if grid.ndim != 3 or min(grid.shape) < 2:
        raise ValueError("Expected an (nx, ny, nz) grid with at least two samples per axis")
    nx, ny, nz = grid.shape
    return _grid_isosurface.extract(
        grid.reshape(nx, -1), ny, nz, np.asarray(origin, dtype=np.float64),
        np.asarray(spacing, dtype=np.float64), float(level), m, bool(quads), t, c,
    )


def get_implicit_isosurface(
    scalar, bounds, resolution, level=0.0, *, method="topological_marching_cubes",
    gradient=None, difference_step=None, edge_intersection="auto",
    bisection_steps=32, bisection_tolerance=1e-9, quads=False,
    triangulation="diagonal", constrain_to_cell=True, callback_limit=2000000,
):
    """从连续函数 scalar(x,y,z) 提取等值面，不要求调用方预采样。

    bounds 为 (2,3) 下/上角，resolution 为三个轴的样点数。
    Dual Contouring 可传 gradient(x,y,z) 的三分量，或用 CGAL 原生
    中心有限差分。有限差分会在格子边界外查询至多 difference_step；
    不提供步长时为最小格距的 0.001 倍。用户回调需可重入、无副作用。
    edge_intersection 可选 linear/bisection，auto 保留两类原生默认策略。

    回调按顺序在当前 Python 进程运行，不会序列化到隔离算法进程。
    对不连续函数、未被边端夹住的交点或非流形结果不作保证。
    """
    from operator import index

    from sindre_cgal import _implicit_isosurface

    if not callable(scalar) or (gradient is not None and not callable(gradient)):
        raise TypeError("Expected callable scalar and gradient functions")
    m,t,c=_output_controls(method,quads,triangulation,constrain_to_cell)
    if edge_intersection not in ("auto","linear","bisection"):
        raise ValueError("Unknown edge intersection strategy")
    if difference_step is not None:
        delta=float(difference_step)
        if not np.isfinite(delta) or delta<=0.0:
            raise ValueError("difference_step must be finite and positive")
    else:
        delta=0.0
    if any(isinstance(x,(bool,np.bool_)) for x in (bisection_steps,callback_limit)):
        raise TypeError("Count parameters must be integers")
    r=tuple(resolution)
    if len(r)!=3 or any(isinstance(x,(bool,np.bool_)) for x in r):
        raise TypeError("resolution must be three integer sample counts")
    return _implicit_isosurface.extract(
        scalar,gradient,np.asarray(bounds,dtype=np.float64,order="C"),tuple(index(x) for x in r),
        float(level),m,bool(quads),t,c,
        edge_intersection=="bisection" or (edge_intersection=="auto" and m==2),
        index(bisection_steps),float(bisection_tolerance),delta,index(callback_limit),
    )
