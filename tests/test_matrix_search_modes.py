import numpy as np
import pytest

from sindre_cgal.matrix_search import get_monotone_matrix_extrema, get_sorted_matrix_match


@pytest.mark.parametrize("objective",["maximum","minimum"])
@pytest.mark.parametrize("shape",[(1,11),(11,1),(7,12),(18,3)])
def test_monotone_extrema_leftmost_ties_and_deep_recursion(objective,shape):
    # Convex Toeplitz absolute distances make a totally monotone argmin;
    # half-integer centers introduce exact ties away from dimension borders.
    rows,cols=shape
    distances=np.abs(np.linspace(-.5,cols-.5,rows)[:,None]-np.arange(cols))
    matrix=distances if objective=="minimum" else -distances
    expected=np.argmin(distances,axis=1)
    np.testing.assert_array_equal(get_monotone_matrix_extrema(matrix,objective=objective),expected)


def test_monotone_extrema_rejects_hidden_nonmonotone_submatrix():
    # Whole-row maxima both occur in column 0; columns 1 and 2 still violate.
    with pytest.raises(ValueError,match="totally monotone"):
        get_monotone_matrix_extrema([[9,1,2],[9,3,2]])
    assert get_monotone_matrix_extrema(np.empty((0,3))).size==0


def test_sorted_matrix_family_rectangular_original_witness():
    matrices=[np.empty((0,2)), [[1,2,4,4],[3,4,5,9]], [[2],[3],[4],[100]], [[2,4]]]
    assert get_sorted_matrix_match(matrices,3.75)==(4.,1,0,2)
    assert get_sorted_matrix_match(matrices,6.)==(9.,1,1,3)
    assert get_sorted_matrix_match(matrices,10.)==(100.,2,3,0)
    assert get_sorted_matrix_match(matrices,101.) is None
    assert get_sorted_matrix_match([],0.) is None
    with pytest.raises(ValueError,match="nondecreasing"):
        get_sorted_matrix_match([[[0,1],[1,0]]],0.)


def test_sorted_matrix_monotonic_predicate_guard_and_duplicate_policy():
    matrices=[[[1,3,4],[3,5,9]], [[2],[3],[8]]]
    seen=[]
    def feasible(value):
        seen.append(value)
        return value>=3
    assert get_sorted_matrix_match(matrices,predicate=feasible)==(3.,0,0,1)
    assert seen==[1.,2.,3.,4.,5.,8.,9.]
    assert get_sorted_matrix_match(matrices,predicate=lambda v: v>10) is None
    with pytest.raises(ValueError,match="monotonic"):
        get_sorted_matrix_match(matrices,predicate=lambda v: v==3)
    with pytest.raises(TypeError,match="bool"):
        get_sorted_matrix_match(matrices,predicate=lambda v: int(v))
