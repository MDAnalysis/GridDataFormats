import numpy as np

from gridData import Grid


def test_grid_dimensions():
    square = Grid(np.zeros((2, 2)), origin=[0, 0], delta=1)
    cube = Grid(np.zeros((2, 2, 2)), origin=[0, 0, 0], delta=1)
    with np.testing.assert_raises(TypeError):
        square.check_compatible(cube)
    square.check_compatible(square)
