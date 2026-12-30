from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from gridData import Grid


def test_restore_grid_metadata():
    metadata = {"units": "nm", "source": {"frame": 5}}
    grid = Grid(np.ones((2, 3)), origin=[0, 0], delta=1, metadata=metadata)
    with TemporaryDirectory() as directory:
        path = str(Path(directory) / "density.pickle")
        grid.save(path)
        restored = Grid(path)
        assert restored.metadata == metadata
        np.testing.assert_array_equal(restored.grid, grid.grid)
        other = Grid(metadata={"old": True})
        other.load(path)
        assert other.metadata == metadata
