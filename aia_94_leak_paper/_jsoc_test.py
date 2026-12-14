import pathlib

import numpy as np
from astropy.io import fits

from aia_94_leak_paper import _jsoc


def test_flat_upside_down(tmp_path: pathlib.Path) -> None:
    """
    A flat field is read the right way up for level 1: the first row of the
    file of ``aia.flatfield`` is the last row of level 1.
    """
    stored = np.arange(12, dtype=np.float32).reshape(4, 3)
    fits.PrimaryHDU(stored).writeto(tmp_path / "flat_1.fits")
    result = _jsoc.flat("aia.flatfield[:#1]", tmp_path)
    assert result.dtype == np.float32
    assert np.array_equal(result[0], stored[-1])
    assert np.array_equal(result, stored[::-1])
