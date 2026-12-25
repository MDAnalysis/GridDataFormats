import numpy as np
from scipy.ndimage import map_coordinates

from gridData import Grid


def test_interpolation_uses_selected_order_for_evaluation():
    values = np.random.RandomState(42).random_sample((6, 7, 8))
    grid = Grid(values, origin=[0, 0, 0], delta=1.0)
    coords = np.array([[1, 2.5, 3], [2, 3.25, 4], [3, 4.75, 5]])
    for order in (3, 4, 5):
        grid.interpolation_spline_order = order
        expected = map_coordinates(values, coords, order=order)
        np.testing.assert_allclose(grid.interpolated(*coords), expected)
