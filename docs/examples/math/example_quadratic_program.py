"""用线性约束求一台设备所需的最低非负产量。"""

from sindre_cgal.quadratic_program import QuadraticProgram

# 最小化 x，约束 x >= 3。
model = QuadraticProgram([1], [[1]], [3], relations=[">="], nonnegative=True)
solution = model.solve()
answer = solution.get_result()
assert answer["objective"] == 3 and model.verify(solution)
print("最小值：", answer["objective"])
