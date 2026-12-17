import astropy.units as u
import named_arrays as na
import numpy as np
import optika
import pytest

import aia_94_leak_paper

filters = aia_94_leak_paper.filters
thick_filter = aia_94_leak_paper.thick_filter
axes = ("y", "x")


@pytest.mark.parametrize("group", thick_filter.groups)
def test_run(group):
    run = filters.run(group)
    assert run.date == thick_filter.date
    # the same frames as the images of the run
    archive = thick_filter.load()
    first = archive.times[group].ndarray[0]
    assert abs((run.time - first).to_value(u.s)) < 0.01
    exposure = archive.exposures[group].ndarray[0]
    assert run.exposure.to_value(u.s) == pytest.approx(exposure.to_value(u.s), abs=1e-3)
    assert run.count.axes == ("signal", "y", "x")
    assert run.count.sum().ndarray > 1e8
    assert run.region == filters.region


@pytest.mark.parametrize("side", ["THIN", "THICK"])
def test_signal(side):
    # the images, averaged over the regions, are the mean signal the noise
    # was accumulated with, but for the offset of each quadrant
    run = filters.run(f"START_{side}")
    disk = run.r.ndarray_aligned(axes) < filters.radius
    signal = filters.signal(side).ndarray_aligned(axes).to_value(u.DN)
    image = run.image.ndarray_aligned(axes).to_value(u.DN)
    assert signal.shape == image.shape
    assert np.median(np.abs(signal - image)[disk]) < 0.1


@pytest.mark.parametrize("side", ["THIN", "THICK"])
def test_variance(side):
    variance = filters.variance(side)
    assert variance.axes == axes
    r = filters.run(f"START_{side}").r.ndarray_aligned(axes)
    variance = variance.ndarray.to_value(u.DN**2)
    # light adds to the read noise wherever it falls, and only there
    assert np.all(variance[r < filters.radius] > 0)
    far = r > 1.7
    assert far.sum() > 10
    assert np.abs(np.mean(variance[far])) < 0.01


def test_line():
    thin, thick = (filters.line(side) for side in ("THIN", "THICK"))
    # the EUV has the same photons through either filter, so the same slope
    assert thick.slope.mean() == pytest.approx(thin.slope.mean(), rel=0.05)
    # which is that of the noise section
    noise = aia_94_leak_paper.noise
    slope = noise.fit(noise.load(aia_94_leak_paper.eclipses.dates[-1])).slope
    assert thin.slope.mean() == pytest.approx(np.nanmean(slope), rel=0.1)
    # the leak is the disk of the photosphere, and most of it is stopped
    assert np.all((thin.limb_darkening > 0.2) & (thin.limb_darkening < 0.9))
    assert np.all(thick.limb_darkening == thin.limb_darkening)
    assert np.all(thin.center > 1.5 * u.DN)
    assert np.all((thick.center > 0 * u.DN) & (thick.center < 0.2 * u.DN))


def test_beyond():
    # beyond the limb the same line finds the halo of the leak through the
    # thin filter, and next to nothing through the thick one: far less than
    # on the disk
    thin, thick = (filters.beyond(side) for side in ("THIN", "THICK"))
    assert np.all(thin > 0.1 * u.DN)
    assert np.all(np.abs(thick) < 0.03 * u.DN)
    assert np.all(np.abs(thick) < filters.line("THICK").center / 3)


def test_attenuation_noise():
    result = filters.attenuation("noise")
    # the thick filter stops nearly all of the leak, but not all
    assert 0.02 < result.leak < 0.08
    assert np.all(result.leak_quadrants > 0.02)
    assert result.leak_spread < result.leak / 3
    assert result.euv is None
    # and so it does in either half of the regions, within the uncertainty,
    # which does not reach zero
    uncertainty = filters.uncertainty("noise")
    for half in filters.halves:
        leak = filters.attenuation("noise", half).leak
        assert leak == pytest.approx(result.leak, abs=uncertainty)
    assert 2 * uncertainty < result.leak


def test_attenuation_half_unknown():
    with pytest.raises(ValueError, match="half"):
        filters.attenuation("noise", "darkest")


@pytest.mark.parametrize("measure", filters.measures)
def test_uncertainty(measure):
    result = filters.attenuation(measure)
    uncertainty = filters.uncertainty(measure)
    # more than the spread among the quadrants, for what they share
    assert result.leak_spread < uncertainty < 0.05


def test_uncertainty_eclipses():
    # the scatter of the eclipses moves the leak they expect through the thin
    # filter, and so what the thick one passes, by what the uncertainty adds
    eclipses = aia_94_leak_paper.eclipses
    scatter = eclipses.growth(eclipses.history()).scatter
    result = filters.attenuation("eclipses")
    # the signals fix the product of the leak and its multiple in the fit, so
    # the more leak, the smaller the multiple
    moved = result.euv + (result.leak - result.euv) / (1 + scatter)
    added = np.sqrt(filters.uncertainty("eclipses") ** 2 - result.leak_spread**2)
    assert moved - result.leak == pytest.approx(added, rel=0.1)


def test_attenuation_eclipses():
    result = filters.attenuation("eclipses")
    # the EUV, measured from the corona, is attenuated as the calibration
    # expects, and as its fine structure is
    assert result.euv == pytest.approx(filters.euv_table, rel=0.1)
    assert result.euv == pytest.approx(thick_filter.transmission(), rel=0.03)
    # the leak far more, as much as the noise says
    assert result.leak < result.euv / 4
    noise = filters.attenuation("noise")
    uncertainty = np.hypot(*(filters.uncertainty(m) for m in filters.measures))
    assert abs(result.leak - noise.leak) < uncertainty


@pytest.mark.parametrize(
    "function", [filters.attenuation, filters.uncertainty, filters.passed]
)
def test_measure_unknown(function):
    with pytest.raises(ValueError, match="measure"):
        function("flat")


@pytest.mark.parametrize("measure", filters.measures)
def test_passed(measure):
    passed = filters.passed(measure)
    assert passed.axes == axes
    passed = passed.ndarray
    r = filters.run("START_THIN").r.ndarray_aligned(axes)
    disk = r < filters.radius
    assert np.all(np.isfinite(passed) == disk)
    # the regions give what the fit to all of them does
    expected = filters.attenuation(measure).leak
    assert np.median(passed[disk]) == pytest.approx(expected, abs=0.015)


def test_expected():
    # with what the thick filter passes put back, the leak with the whole Sun
    # up is the leak of the eclipses, within the scatter of the eclipses
    # about their growth
    eclipses = aia_94_leak_paper.eclipses
    image = thick_filter.leak().detector
    ratio = thick_filter.ring(image, 0, 0.1) / thick_filter.ring(
        thick_filter.expected().image, 0, 0.1
    )
    passed = filters.attenuation("noise").leak / thick_filter.transmission()
    scatter = eclipses.growth(eclipses.history()).scatter
    assert float(ratio) / (1 - passed) == pytest.approx(1, abs=2 * scatter)


def test_metal():
    # the extra zirconium attenuates the EUV as the calibration expects
    euv = float(filters.metal(filters.wavelength_euv).ndarray)
    assert euv == pytest.approx(filters.euv_table, rel=0.02)
    # and would stop nearly all visible light that crossed it, by every
    # measurement of the constants
    for table in filters.tables:
        most = filters.metal_visible(table)
        assert 0 < most < euv / 4
        for end in filters.visible:
            assert most >= float(filters.metal(end, table).ndarray)
    # the default of optika is the first of them
    assert filters.metal_visible() == filters.metal_visible(filters.tables[0])


def test_metal_reaches():
    # only by the constants of the film does the metal pass as much light as
    # the thick filter does of the leak, as Section 4 says
    leak = filters.attenuation("noise").leak
    for table in ("querry", "lynch"):
        assert filters.metal_reaches(leak, table) is None
    wavelength = filters.metal_reaches(leak, "palm")
    short, long = filters.visible
    assert short < wavelength < long
    assert float(filters.metal(wavelength, "palm").ndarray) == pytest.approx(
        leak, rel=0.01
    )


@pytest.mark.parametrize("table", filters.tables)
def test_metal_thin_film(table):
    # the reflections at the surfaces of the filters, their oxide, and the
    # mesh they are supported by are left out of the ratio, since they are
    # the same for both
    wavelength = na.geomspace(*filters.visible, axis="wavelength", num=11)
    rays = optika.rays.RayVectorArray(
        wavelength=wavelength,
        direction=na.Cartesian3dVectorArray(0, 0, 1),
    )
    efficiency = {
        name: optika.materials.ThinFilmFilter(
            layer=optika.materials.Layer(
                chemical=optika.chemicals.Chemical("Zr", table=table),
                thickness=thickness,
            ),
            layer_oxide=optika.materials.Layer(chemical="ZrO2", thickness=5 * u.nm),
            mesh=optika.materials.meshes.Mesh(
                chemical="Ni",
                efficiency=1,
                pitch=1 / u.mm,
            ),
        ).efficiency(rays=rays, normal=na.Cartesian3dVectorArray(0, 0, -1))
        for name, thickness in filters.zirconium.items()
    }
    ratio = (efficiency["thick"] / efficiency["thin"]).ndarray
    expected = filters.metal(wavelength, table).ndarray
    assert ratio == pytest.approx(expected, rel=0.01)
