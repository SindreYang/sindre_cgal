# 几何进阶示例

以下示例对应当前源码。若安装的是旧版本，请查对应发行的 API 文档。

## 获得最小包围球和支撑点

支撑点决定最小包围球。编号引用输入行；同坐标重复点返回首行编号。

```python
import numpy as np
from sindre_cgal.geometry_primitives import get_minimum_enclosing_ball_with_support

points = np.array([[-4., 0., 0.], [4., 0., 0.], [0., 1., 0.]])
center, radius, support = get_minimum_enclosing_ball_with_support(points)
print(center, radius, points[support])
```

同一入口也能计算二维最小包围圆。中心和半径用 NumPy `float64` 导出。

## 用精确代数根判号

比较、判号和隔离不会用浮点中点代替真正的代数根。

```python
from sindre_cgal.algebraic_roots import AlgebraicRoot

root = AlgebraicRoot.from_index([-2, 0, 1], 1)
assert root.is_zero_at([-2, 0, 1])
low, high = root.get_approximation(bits=80)
print(low, high)
```

系数从常数项起写。区间端点是 `Fraction`，可继续用于精确计算。

## 直接复用圆弧交点

需要继续拆弧、比较或取交时，把交点原生对象传给下一步，无需转浮点后重新构造。

```python
from sindre_cgal.circular_kernel import CircularArc2, Line2, intersect

arc = CircularArc2.from_points([[1., 0.], [0., 1.], [-1., 0.]])
line = Line2.from_points([[0., -2.], [0., 2.]])
kind, point, multiplicity = intersect(arc, line)[0]
part_a, part_b = arc.split(point)
```

交集可能为空，也可能返回重合的弧或线段。按 `kind` 选择对应处理方式；仅在需要浮点数据时调用 `get_coordinates()`。

从 [API 索引](index.md) 查找其他操作。
