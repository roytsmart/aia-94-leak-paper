import dataclasses
import itertools

import astropy.units as u
import numpy as np
import pytest

import aia_94_leak_paper

thick_filter = aia_94_leak_paper.thick_filter
eclipses = aia_94_leak_paper.eclipses
rate = u.DN / u.s


def ring(image, inner, outer, sector=None, quadrant=None) -> float:
    """The median of an image in a ring, as a number: per second for an image of the leak."""
    value = thick_filter.ring(image, inner, outer, sector, quadrant)
    return float(u.Quantity(value).value)


def test_load():
    archive = thick_filter.load()
    assert archive.date == thick_filter.date
    assert set(archive.images) == set(thick_filter.groups)
    for group in thick_filter.groups:
        image = archive.images[group]
        assert image.axes == ("time", "y", "x")
        assert image.shape["time"] == thick_filter.frames
        # equal to the millisecond, as the frames of a run are
        exposures = archive.exposures[group].ndarray.to_value(u.s)
        assert exposures == pytest.approx(exposures[0], abs=1e-3)
    assert archive.closed.axes == ("time", "y", "x")
    assert archive.closed.shape["time"] >= thick_filter.frames
    # the frames through the thin filter come before the run and after it
    times = {group: archive.times[group].ndarray for group in thick_filter.groups}
    assert times["START_THIN"].max() < times["START_THICK"].min()
    assert times["START_THICK"].max() < times["END_THICK"].min()
    assert times["END_THICK"].max() < times["END_THIN"].min()
    # each filter has its own flat field, and the field ends within the detector's corners
    assert set(archive.flats) == {"THIN", "THICK"}
    assert archive.flat_records["THIN"] != archive.flat_records["THICK"]
    side = archive.binning * archive.closed.shape["x"] * u.pix
    assert side / 2 < archive.edge < side / np.sqrt(2)
    assert archive.distance.max() > archive.edge


def test_closed():
    # with the shutter closed the camera reads its pedestal and little else
    archive = thick_filter.load()
    closed = archive.closed.mean("time")
    assert 100 * u.DN < closed.min()
    assert closed.max() - closed.min() < 5 * u.DN


def test_transmission():
    # the thick filter passes of the EUV about what its extra zirconium
    # would, and what the structure of the whole corona gives
    tau = thick_filter.transmission()
    assert tau == pytest.approx(aia_94_leak_paper.filters.euv_table, rel=0.1)
    assert tau == pytest.approx(
        aia_94_leak_paper.filters.attenuation("eclipses").euv, rel=0.03
    )


def test_signal():
    # the light on the detector through each filter: the leak is what the thin
    # one passes beyond the EUV
    thin, thick = (thick_filter.signal(side) for side in ("THIN", "THICK"))
    assert thin.axes == thick.axes == ("y", "x")
    assert ring(thin, 0, 0.1) > 2 * ring(thick, 0, 0.1) > 0
    both = [thick_filter.signal("THIN", end) for end in thick_filter.ends]
    assert np.allclose((both[0] + both[1]).ndarray / 2, thin.ndarray)


def test_leak():
    image = thick_filter.leak()
    assert image.detector.axes == ("y", "x")
    assert image.detector.unit.is_equivalent(rate)
    center = ring(image.detector, 0, 0.1)
    # the leak of the last eclipse, carried on at its doubling time, give or
    # take what the thick filter may pass
    leaks = eclipses.history()
    last = leaks[-1]
    doubling = eclipses.growth(leaks).doubling
    years = (
        (np.datetime64(thick_filter.date) - np.datetime64(last.date))
        / np.timedelta64(1, "D")
    ) / 365.25
    grown = last.center * 2 ** (years * u.yr / doubling).to_value(u.one)
    assert center == pytest.approx(grown.to_value(rate), rel=0.15)
    # it is most of the signal of the quiet Sun there
    assert center > 2 * ring(image.euv, 0, 0.1)
    # and a limb-darkened disk with a faint, broad wing
    assert ring(image.detector, 0.8, 0.9) < 0.8 * center
    wing = ring(image.detector, 1.1, 1.2)
    assert 0.08 * center < wing < 0.2 * center
    assert ring(image.detector, 1.3, 1.4) < wing


@pytest.mark.parametrize("inner, outer", [(0, 0.3), (0.5, 0.8), (1.1, 1.3)])
def test_leak_ends(inner, outer):
    # the two ends of the run, an hour and a half apart, give the same leak
    start, end = (
        ring(thick_filter.leak(e).detector, inner, outer) for e in thick_filter.ends
    )
    assert start == pytest.approx(end, rel=0.02)


@pytest.mark.parametrize("quadrant", range(4))
@pytest.mark.parametrize("inner, outer", [(0, 0.3), (0.3, 0.9), (1.05, 1.15)])
def test_leak_ends_quadrant(inner, outer, quadrant):
    # in a quadrant too, once the drift of its offset between the frames
    # through the two filters is taken out
    start, end = (
        ring(thick_filter.leak(e).detector, inner, outer, quadrant=quadrant)
        for e in thick_filter.ends
    )
    exposure = thick_filter.load().exposures["START_THIN"].ndarray[0].to_value(u.s)
    assert abs(start - end) * exposure < 0.02


def test_drift():
    # a few hundredths of a DN, in a frame whose read noise is about one
    assert 0.005 * u.DN < thick_filter.drift() < 0.05 * u.DN


def test_leak_smooth_around_the_sun():
    # beyond the limb the leak is nearly the same all the way round, where
    # the corona is not
    image = thick_filter.leak()
    sectors = ("east", "west", "north", "south")
    wing, euv = (
        np.array([ring(a, 1.2, 1.4, s) for s in sectors])
        for a in (image.detector, image.euv)
    )
    assert wing.std() / wing.mean() < 0.15
    assert euv.std() / euv.mean() > 2 * wing.std() / wing.mean()


def test_leak_without_the_step_of_the_flat():
    # beyond the limb the flat field steps up; the leak on the detector does
    # not rise with it, so in level 1 it steps down
    archive = thick_filter.load()
    image = thick_filter.leak()
    rings = list(itertools.pairwise(thick_filter.step))
    flat = [ring(archive.flats["THIN"], *edges) for edges in rings]
    detector = [ring(image.detector, *edges) for edges in rings]
    level_1 = [ring(image.level_1, *edges) for edges in rings]
    assert flat[1] > 1.1 * flat[0]
    assert detector[1] < detector[0]
    assert level_1[1] / level_1[0] < detector[1] / detector[0]


def test_disk():
    result = thick_filter.disk()
    image = thick_filter.leak()
    # the model of the eclipses fits the leak with the whole Sun up, on the
    # disk and in the wing
    for inner, outer in [(0, 0.1), (0.5, 0.6), (1.1, 1.2), (1.2, 1.3)]:
        assert ring(result.image, inner, outer) == pytest.approx(
            ring(image.detector, inner, outer), rel=0.05
        )
    # with a limb darkening of the photosphere, and about half of the light in
    # a wing narrower than the disk
    assert 0.3 < result.limb_darkening < 0.8
    assert 0.3 < result.psf.eta < 0.6
    assert 0.5 < result.psf.sigma < 1


def test_response():
    response = thick_filter.response()
    assert response.axes == ("y", "x")
    image = thick_filter.leak()
    # it is defined inside the field and nowhere else
    axes = ("y", "x")
    defined = np.isfinite(response.ndarray_aligned(axes))
    inside = (image.distance < image.edge).ndarray_aligned(axes)
    assert np.array_equal(defined, inside)
    # it is about one, and more toward the west of the detector than the east
    assert ring(response, 0, 0.9) == pytest.approx(1, abs=0.03)
    assert ring(response, 0.3, 0.9, "west") > 1.05 * ring(response, 0.3, 0.9, "east")
    # with it the round disk follows the leak far better than without
    ratio = (image.detector / thick_filter.disk().image).ndarray_aligned(axes)
    r = image.r.ndarray_aligned(axes)
    disk = r < 0.9
    values = response.ndarray_aligned(axes)

    def spread(a):
        return 1.4826 * np.median(np.abs(a - np.median(a)))

    assert spread((ratio / values)[disk]) < 0.5 * spread(ratio[disk])


def test_response_without_active_regions(monkeypatch):
    # the bins where the EUV is bright do not enter the pattern: whatever the
    # leak is there, what is around them fills them
    module = thick_filter._model
    expected = thick_filter.response().ndarray_aligned(("y", "x"))
    image = thick_filter.leak()
    active = image.euv >= thick_filter.bright
    share = active.ndarray[(image.r < 0.9).ndarray_aligned(("y", "x"))].mean()
    assert 0.01 < share < 0.1
    spoiled = dataclasses.replace(
        image, detector=np.where(active, 2 * image.detector, image.detector)
    )
    disk = thick_filter.disk()
    monkeypatch.setattr(module, "leak", lambda: spoiled)
    monkeypatch.setattr(module, "disk", lambda: disk)
    result = module.response.__wrapped__().ndarray_aligned(("y", "x"))
    assert np.allclose(result, expected, equal_nan=True)


def test_shading():
    # on the disk the pattern is the response, relative to disk center, and
    # beyond the limb one
    axes = ("y", "x")
    run = thick_filter.load()
    result = thick_filter.shading(run.position, run.center, run.radius)
    values = result.ndarray_aligned(axes)
    response = thick_filter.response()
    r = thick_filter.leak().r.ndarray_aligned(axes)
    assert np.all(values[r >= 1] == 1)
    assert ring(result, 0, 0.1) == pytest.approx(1)
    ratio = values / response.ndarray_aligned(axes)
    assert np.allclose(ratio[r < 1], ratio[r < 1][0])
    # west brighter than east
    assert ring(result, 0.3, 0.9, "west") > 1.1 * ring(result, 0.3, 0.9, "east")


@pytest.mark.parametrize("date", [eclipses.dates[0], eclipses.dates[-1]], ids=str)
def test_shading_stays_on_the_detector(date):
    # the disk is elsewhere on the detector, and of another size, in other
    # images, and the pattern stays where it is
    axes = ("y", "x")
    run = thick_filter.load()
    eclipse = eclipses.load(date, images=False)
    here, there = (
        thick_filter.shading(a.position, a.center, a.radius).ndarray_aligned(axes)
        for a in (run, eclipse)
    )
    inside = [
        np.hypot(
            *(
                c.broadcast_to(eclipse.flat.shape).ndarray_aligned(axes)
                for c in (a.position.x, a.position.y)
            )
        )
        < 1
        for a in (run, eclipse)
    ]
    both = inside[0] & inside[1]
    assert not np.array_equal(*inside)
    assert np.array_equal(here[both], there[both])
    # where its disk reaches beyond that of the run, it is carried on
    assert np.all(np.isfinite(there))
    beyond = inside[1] & ~inside[0]
    assert np.all((0.7 < there[beyond]) & (there[beyond] < 1.4))


@pytest.mark.parametrize("end", thick_filter.ends)
def test_pattern_turns_over_at_the_limb(end):
    # just inside the limb the west is brighter than the east, and just
    # beyond it the east is brighter than the west, at each end of the run,
    # so no one map across the detector times the disk and its wing is the leak
    image = thick_filter.leak(end).detector
    inside = ring(image, 0.9, 0.97, "east") / ring(image, 0.9, 0.97, "west")
    beyond, response = (
        ring(a, *thick_filter.pattern_wing, "east")
        / ring(a, *thick_filter.pattern_wing, "west")
        for a in (image, thick_filter.response())
    )
    assert inside < 0.85
    assert beyond > 1.1
    # smoothing keeps the two sides of the limb apart
    assert response > 1.1


def test_texture():
    # the leak carries little of the fine structure of the flat field
    share, spread = thick_filter.texture()
    assert 0 < share < 0.4
    # the quadrants scatter by more than the regression over all of them says
    assert 0.02 < spread < 0.1


@pytest.mark.parametrize("sector", ["east", "west", "north", "south"])
def test_ring_sector(sector):
    image = thick_filter.leak()
    whole = ring(image.detector, 0.3, 0.6)
    assert ring(image.detector, 0.3, 0.6, sector) == pytest.approx(whole, rel=0.25)


def test_around():
    image = thick_filter.leak()
    angle, wing = thick_filter.around(image.detector, 1.2, 1.4, count=8)
    assert angle.shape == wing.shape == (8,)
    assert np.all(np.diff(angle) == 45)
    assert wing.unit.is_equivalent(rate)
    # the sectors together are the ring
    assert np.median(wing.to_value(rate)) == pytest.approx(
        ring(image.detector, 1.2, 1.4), rel=0.1
    )


def test_edge():
    image = thick_filter.leak()
    inside, outside, far = thick_filter.edge(image.detector)
    # the leak falls at the edge of the field, though not to nothing
    assert 0 * rate < far < outside < 0.8 * inside
    # and in no corner, at either end of the run, is it near what the fit to
    # the eclipses has there
    expected = thick_filter.edge(thick_filter.expected().image)[2]
    for end in thick_filter.ends:
        for q in range(4):
            corner = thick_filter.edge(thick_filter.leak(end).detector, quadrant=q)[2]
            assert abs(corner) < 0.25 * expected
    # the EUV all but ends there
    inside, outside, far = thick_filter.edge(image.euv)
    assert outside < 0.2 * inside
    assert abs(far) < 0.1 * inside


def test_expected():
    result = thick_filter.expected()
    image = thick_filter.leak()
    # the leak of the last eclipse, carried on at its doubling time, give or
    # take what the thick filter may pass
    assert ring(image.detector, 0, 0.1) == pytest.approx(
        ring(result.image, 0, 0.1), rel=0.15
    )
    assert result.amplitude > eclipses.history()[-1].amplitude
    # it has the shape of the leak on the disk and beyond the limb, since its
    # shape is fit to this leak; in the corners, where it knows nothing of the
    # edge of the field, it is far too bright
    center = ring(result.image, 0, 0.1) / ring(image.detector, 0, 0.1)

    def excess(inner, outer, sector=None):
        a, b = (ring(x, inner, outer, sector) for x in (result.image, image.detector))
        return a / b / center

    for sector in ("east", "west", "north", "south"):
        assert excess(0.3, 0.9, sector) == pytest.approx(1, abs=0.05)
    assert excess(*thick_filter.wing) == pytest.approx(1, abs=0.1)
    assert excess(1.2, 1.4) == pytest.approx(1, abs=0.1)
    assert thick_filter.edge(result.image)[2] > 5 * thick_filter.edge(image.detector)[2]
