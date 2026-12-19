"""在各行各列递增的矩阵中查找达到阈值的最小元素。"""

from sindre_cgal.matrix_search import get_sorted_matrix_match

matrix = [[1, 2, 4, 4], [3, 4, 5, 9]]
value, matrix_id, row, col = get_sorted_matrix_match([matrix], 3.75)
assert value == 4 and matrix[row][col] == value
print("匹配值和位置：", value, (matrix_id, row, col))
