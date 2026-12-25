import numpy as np

from gridData import Grid


def test_resample_rectangular_grid():
    grid = Grid(np.ones((3, 4, 5)), origin=np.zeros(3), delta=1.0)
    result = grid.resample_factor(2)
    assert result.grid.shape == (5, 7, 9)
    for old, new in zip(grid.midpoints, result.midpoints):
        np.testing.assert_allclose(new[::2], old)
