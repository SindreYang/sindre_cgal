"""读取二维多项式的指定系数与总次数。"""

from sindre_cgal.polynomial_modes import ExactPolynomial

p = ExactPolynomial({(0, 0): 1, (1, 1): 2}, dimension=2)
assert p.get_coefficient((1, 1)) == 2 and p.get_degree() == 2
print("xy 项系数：", p.get_coefficient((1, 1)))
