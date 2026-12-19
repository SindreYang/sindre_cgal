"""计算两个多项式的首一最大公因子。"""

from fractions import Fraction

from sindre_cgal.polynomial_algorithms import get_polynomial_gcd

# (3x+1) 与 (3x+1)(7x+2)，输入系数按常数项到最高次项排列。
a = [1, 3]
b = [2, 13, 21]
gcd = get_polynomial_gcd(a, b)
assert gcd.tolist() == [Fraction(1, 3), Fraction(1, 1)]

print("计算两个多项式的首一最大公因子：验证通过")
