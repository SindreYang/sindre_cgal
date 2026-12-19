"""区分带边界与不带边界的半球。"""

from sindre_cgal.spherical_nef import SphericalNefSet

open_hemisphere = SphericalNefSet.from_hemisphere((0, 0, 1), closed=False)
closed_hemisphere = SphericalNefSet.from_hemisphere((0, 0, 1))
assert open_hemisphere < closed_hemisphere < SphericalNefSet.sphere()
print("开半球是闭半球的真子集。")
