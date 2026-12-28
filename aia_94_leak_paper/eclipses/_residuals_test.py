import numpy as np
import pytest

import aia_94_leak_paper

eclipses = aia_94_leak_paper.eclipses


@pytest.mark.parametrize(
    "date",
    [d for d in eclipses.dates if d.year >= eclipses.onset],
    ids=str,
)
def test_residuals(date):
    result = eclipses.residuals(date)
    assert result.date == date
    center = eclipses.fit(date).center
    residual = result.residual.ndarray[result.use.ndarray]
    assert abs(np.median(residual)) < 0.02 * center
    # no more than a fifth of the leak is left across a radius, in any
    # direction, on the plateau of the whole disk, most of which is not fit
    # and which is short where the disk sets early
    gradient = result.gradient
    assert np.hypot(gradient.x, gradient.y) < 0.2 * center


def test_pattern_left():
    # the pattern measured on one day holds in every eclipse: the fits leave
    # little of its gradient, less than they differ from one another by, and
    # in none of them as much as there is
    result = eclipses.pattern_left()
    assert result.left.size == sum(d.year >= eclipses.onset for d in eclipses.dates)
    assert 0.07 < result.pattern < 0.2
    assert abs(result.mean) < result.scatter < 0.3 * result.pattern
    assert np.abs(result.left).max() < result.pattern
