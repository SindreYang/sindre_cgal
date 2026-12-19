"""求一个点到一条线段的精确平方距离。"""

from fractions import Fraction

from sindre_cgal.convex_distance import get_exact_convex_hull_distance

result = get_exact_convex_hull_distance([[1, 0]], [[0, 0], [1, 2]])
assert result["squared_distance"] == Fraction(4, 5)
print("平方距离：", result["squared_distance"])
