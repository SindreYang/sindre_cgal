"""从两个有序数列中找不小于阈值的最小配对和。"""

from sindre_cgal.sorted_pair_sums import get_pair_sum_lower_bound

left = [-5, -2, 1]
right = [0, 2, 9]
value, i, j = get_pair_sum_lower_bound(left, right, -3)
assert (value, i, j) == (-3.0, 0, 1)
assert value == left[i] + right[j]
assert get_pair_sum_lower_bound(left, right, 11) is None

print("从两个有序数列中找不小于阈值的最小配对和：验证通过")
