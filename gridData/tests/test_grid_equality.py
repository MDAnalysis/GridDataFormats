import numpy as np

from gridData.core import Grid


def test_grid_equality():
    grid = Grid(np.ones(3), origin=[0], delta=1)
    assert grid == Grid(np.ones(3), origin=[0], delta=1)
    assert grid != Grid(np.ones(3), origin=[0], delta=2)
    assert grid != Grid(np.ones(2), origin=[0], delta=1)
