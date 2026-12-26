import numpy as np

from gridData.core import Grid


def test_integer_midpoints():
    edges = np.array([30000, 30002, 30004], dtype=np.int16)
    grid = Grid(np.zeros((2, 2, 2)), edges=[edges] * 3)
    np.testing.assert_allclose(grid.origin, [30001] * 3)
    np.testing.assert_allclose(grid.midpoints[0], [30001, 30003])
