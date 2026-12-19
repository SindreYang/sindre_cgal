"""从上下两条半圆弧中找出下包络。"""

from sindre_cgal.envelope_2 import get_curved_envelope

top = [[-1, 0], [0, 1], [1, 0]]
bottom = [[-1, 0], [0, -1], [1, 0]]
env = get_curved_envelope(arcs=[top, bottom], side="lower", x_monotone=True)
assert env.interval_sources.tolist() == [1]
print("下包络对应的输入弧号：", env.interval_sources)
