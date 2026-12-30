import itertools

import aastex
import astropy.units as u
import numpy as np

import aia_94_leak_paper

__all__ = [
    "variables",
]


def _pending(name: str) -> aastex.Variable:
    """
    A quantity the analysis has not produced yet, marked where it is cited.

    Every number in this article is computed by the analysis, and these are
    the ones it has no answer for yet. They are written into the text as a
    bold ``XX`` rather than guessed at or left out, so that a draft shows
    plainly what is still owed and no placeholder can be mistaken for a
    measurement. ``??`` is avoided since it is what LaTeX prints for an
    unresolved cross-reference, which the tests look for.
    """
    return aastex.Variable(name=name, value=aastex.NoEscape(r"\textbf{XX}"))


def _figures(value: float, digits: int = 2) -> str:
    """
    A number written to some significant figures, which is all a measurement
    here supports.

    The zeros among the figures are written too: a number rounded and then
    printed as a float loses them, and 0.90 written as 0.9 claims one figure
    rather than two.
    """
    mantissa, exponent = f"{value:.{digits - 1}e}".split("e")
    decimals = max(digits - 1 - int(exponent), 0)
    return f"{float(f'{mantissa}e{exponent}'):.{decimals}f}"


def _measured(value: u.Quantity, digits: int = 2) -> aastex.NoEscape:
    """A quantity written to some significant figures, with its unit."""
    text = value.to_string(
        format="latex_inline",
        formatter=lambda v: _figures(v, digits),
    )
    return aastex.NoEscape(rf"\ensuremath{{{text[1:~0]}}}")


def _percent(fraction: float) -> aastex.NoEscape:
    """A fraction written as a percentage, to two significant figures."""
    return aastex.NoEscape(rf"{_figures(fraction * 100)}\%")


def variables() -> list[aastex.Variable]:
    """
    A list of LaTeX variables for every numeric quantity cited in the prose.

    Reference these macros in section strings instead of hardcoding numbers so
    that the text stays in sync with the analysis.
    """
    eclipses = aia_94_leak_paper.eclipses
    date_ingress = aia_94_leak_paper.figures.date_ingress
    dates = eclipses.dates
    leaks = eclipses.history()
    soonest = min(leaks, key=lambda k: k.sunset)
    growth = eclipses.growth(leaks)
    rate = u.DN / u.s
    first, last = leaks[0], leaks[-1]
    fraction = (last.center / last.quiet).to_value(u.percent)
    pattern = eclipses.pattern_left()
    since = [k for k in leaks if k.date.year >= eclipses.onset]
    wing_lost = [k.lost for k in since]
    run = aia_94_leak_paper.noise.load(date_ingress)
    noise = aia_94_leak_paper.noise.fit(run)
    disk = aia_94_leak_paper.noise.disk(run)
    # the noise method measures the leak once the leak is three times the
    # typical spread of the method among the quadrants of the detector
    history = aia_94_leak_paper.noise.history()
    spread = aia_94_leak_paper.noise.spread()
    measured = [
        (n, k)
        for n, k, m in zip(
            history, leaks, aia_94_leak_paper.noise.measured(history, leaks)
        )
        if m
    ]
    ratios = [(n.rate / k.center).to_value(u.percent) for n, k in measured]
    filters = aia_94_leak_paper.filters
    attenuation = {
        measure: filters.attenuation(measure) for measure in filters.measures
    }
    # how much of the leak the thick filter passes is written to the decimals
    # of its uncertainty, by each measure
    leak_error = {
        measure: _figures(filters.uncertainty(measure), digits=1)
        for measure in filters.measures
    }
    leak = {
        measure: f"{a.leak:.{len(leak_error[measure].split('.')[-1])}f}"
        for measure, a in attenuation.items()
    }
    metal = {table: filters.metal_visible(table) for table in filters.tables}
    # the shortest wavelength at which the metal of the thick filter passes as
    # much as the filter does of the leak, by the least absorbing measurement
    # of the optical constants of zirconium, the only one by which it does
    reaches = filters.metal_reaches(attenuation["noise"].leak, table="palm")
    # the leak with the whole Sun up, from the ends of the run through the
    # thick filter: at disk center, against the EUV there and against what
    # the eclipses expect; the disk through a point spread function fit to
    # it; its wing, how even it is around the Sun, and how much brighter
    # there, relative to disk center, the fit to the eclipses is; how the two
    # ends of the run differ; and how it meets the flat field, the detector,
    # and the edge of the field
    thick_filter = aia_94_leak_paper.thick_filter
    whole = thick_filter.leak()
    whole_disk = thick_filter.disk()
    whole_expected = thick_filter.expected()
    whole_archive = thick_filter.load()
    whole_center = thick_filter.ring(whole.detector, 0, 0.1)
    whole_euv = thick_filter.ring(whole.euv, 0, 0.1)
    whole_wing = thick_filter.ring(whole.detector, *thick_filter.wing)
    whole_ratio = (
        whole_center / thick_filter.ring(whole_expected.image, 0, 0.1)
    ).to_value(u.one)
    # what the thick filter passes of the leak is taken away with the EUV
    whole_passed = attenuation["noise"].leak / thick_filter.transmission()
    # the share of the leak in the signal at disk center, with that put back
    whole_share = (whole_center / (whole_center + whole_euv)).to_value(u.one)
    whole_share = whole_share / (1 - whole_passed)
    # how far the wing over disk center of the disk through its point spread
    # function is from that of the leak, just beyond the limb and farther out
    whole_excess, whole_excess_far = (
        (
            thick_filter.ring(whole_expected.image, *ring)
            / thick_filter.ring(whole.detector, *ring)
        ).to_value(u.one)
        * whole_ratio
        - 1
        for ring in (thick_filter.wing, aia_94_leak_paper.figures.ring_around)
    )
    rings = [(lo, lo + 0.1) for lo in np.arange(0, 0.85, 0.1)] + [thick_filter.wing]
    whole_ends = max(
        abs(
            (
                thick_filter.ring(thick_filter.leak("START").detector, *ring)
                / thick_filter.ring(thick_filter.leak("END").detector, *ring)
            ).to_value(u.one)
            - 1
        )
        for ring in rings
    )
    # the same in each quadrant of the wing, where what the whole rings
    # average away shows, and in the corners beyond the edge of the field
    whole_both = [thick_filter.leak(end).detector for end in thick_filter.ends]
    whole_start, whole_end = (
        u.Quantity(
            [
                thick_filter.ring(image, *ring, quadrant=q)
                for ring in [thick_filter.wing, aia_94_leak_paper.figures.ring_around]
                for q in range(4)
            ]
        )
        for image in whole_both
    )
    whole_ends_quadrant = np.abs(whole_start / whole_end - 1).max().to_value(u.one)
    whole_corner_max = max(
        thick_filter.edge(image, quadrant=q)[2]
        for image in whole_both
        for q in range(4)
    )
    around = {
        name: thick_filter.around(a, *aia_94_leak_paper.figures.ring_around)[1]
        for name, a in {"leak": whole.detector, "euv": whole.euv}.items()
    }
    around = {name: (a.std() / a.mean()).to_value(u.one) for name, a in around.items()}
    texture, texture_error = thick_filter.texture()
    flat_step = [
        thick_filter.ring(whole_archive.flats["THIN"], lo, hi)
        for lo, hi in itertools.pairwise(thick_filter.step)
    ]
    response = thick_filter.response()
    whole_edge = thick_filter.edge(whole.detector)
    entrance = aia_94_leak_paper.entrance
    monitor = entrance.load()
    bright = entrance.brightness(monitor)
    comparison = entrance.compare()
    first_dominant = int(np.flatnonzero(comparison.dominant)[0])
    dems = aia_94_leak_paper.dems
    date_dem = dems.date_dem
    shown = dems.summary(date_dem)
    summaries = dems.history()
    early = [s for s in summaries if s.date.year < eclipses.onset]
    return [
        # the eclipses the leak is measured in, and the years they span
        aastex.Variable(name="numEclipses", value=len(dates)),
        aastex.Variable(name="yearFirst", value=min(dates).year),
        aastex.Variable(name="yearLast", value=max(dates).year),
        # the share of the frames of the umbra trimmed from each end of the dark
        aastex.Variable(name="umbraTrim", value=_percent(eclipses.trim)),
        # the leak at disk center in the first and the last eclipse
        aastex.Variable(name="leakFirst", value=_measured(first.center.to(rate))),
        aastex.Variable(name="leakLast", value=_measured(last.center.to(rate))),
        # the year the leak began to grow exponentially, and how fast
        aastex.Variable(name="yearOnset", value=growth.since),
        aastex.Variable(name="doublingTime", value=_measured(growth.doubling)),
        # how long after the EUV edge the visible disk is half set near disk
        # center: the median over the eclipses since the onset, and the
        # earliest and the latest of all
        aastex.Variable(
            name="sunsetDelay",
            value=_measured(
                np.median(
                    u.Quantity(
                        [k.sunset for k in leaks if k.date.year >= eclipses.onset]
                    )
                )
            ),
        ),
        aastex.Variable(
            name="sunsetEarliest", value=_measured(min(k.sunset for k in leaks))
        ),
        aastex.Variable(
            name="sunsetLatest", value=_measured(max(k.sunset for k in leaks))
        ),
        # the window the leak is read in: how long before the setting it
        # starts and ends, how far from disk center its bins lie, and the
        # width the setting is given
        aastex.Variable(name="windowLead", value=_measured(eclipses.window[0])),
        aastex.Variable(name="windowLag", value=_measured(eclipses.window[1])),
        aastex.Variable(name="windowOpens", value=_measured(eclipses.gone)),
        # the shortest window among the eclipses, that of the earliest
        # setting, and the shortest an eclipse is read with
        aastex.Variable(
            name="windowShortest",
            value=_measured(
                soonest.sunset
                - eclipses.window[1]
                - max(soonest.sunset - eclipses.window[0], eclipses.gone)
            ),
        ),
        aastex.Variable(
            name="windowShortestDate",
            value=aastex.NoEscape(
                f"{soonest.date:%Y} {soonest.date:%B} {soonest.date.day}"
            ),
        ),
        aastex.Variable(name="windowRefused", value=_measured(eclipses.shortest)),
        aastex.Variable(
            name="windowExtent",
            value=aastex.NoEscape(rf"\ensuremath{{{eclipses.extent:g}\,R_\odot}}"),
        ),
        aastex.Variable(name="settingWidth", value=_measured(eclipses.width)),
        # the least and the most of the leak missing in the window near disk
        # center with the wing of the part of the disk already set, since the
        # onset
        aastex.Variable(name="wingLostLeast", value=_percent(min(wing_lost))),
        aastex.Variable(name="wingLostMost", value=_percent(max(wing_lost))),
        # the eclipse whose ingress is shown, and when its visible disk set after the EUV edge
        aastex.Variable(
            name="ingressDate",
            value=aastex.NoEscape(
                f"{date_ingress:%Y} {date_ingress:%B} {date_ingress.day}"
            ),
        ),
        aastex.Variable(
            name="ingressSunset",
            value=_measured(eclipses.fit(date_ingress).sunset),
        ),
        # the gradient of the pattern of the leak along the x axis of the
        # detector, per solar radius, and what the fits to the eclipses since
        # the onset leave of it on their plateaus, with its scatter among them
        aastex.Variable(name="patternGradient", value=_percent(pattern.pattern)),
        aastex.Variable(
            name="patternLeft",
            value=aastex.NoEscape(rf"\ensuremath{{{100 * pattern.mean:.1f}}}\%"),
        ),
        aastex.Variable(
            name="patternLeftScatter",
            value=aastex.NoEscape(rf"\ensuremath{{{100 * pattern.scatter:.1f}}}\%"),
        ),
        # the fraction of the signal at disk center that is leak, in the last eclipse
        aastex.Variable(
            name="leakFractionQuietSun",
            value=aastex.NoEscape(rf"{_figures(fraction)}\%"),
        ),
        # the noise of the run on the day of the ingress shown
        aastex.Variable(name="noiseFrames", value=aia_94_leak_paper.noise.frames),
        aastex.Variable(name="readNoise", value=_measured(np.nanmean(noise.read))),
        aastex.Variable(
            name="noiseSlope", value=_measured(np.nanmean(noise.slope) * u.DN)
        ),
        aastex.Variable(name="noiselessCenter", value=_measured(noise.noiseless)),
        aastex.Variable(
            name="noiselessSpread", value=_measured(noise.spread, digits=1)
        ),
        # the map of the noiseless signal on that day: its limb darkening, how
        # much it grows per DN of the 94 Å signal of a region, and the part of
        # that signal it is at disk center
        aastex.Variable(
            name="noiseLimbDarkening",
            value=aastex.NoEscape(rf"\ensuremath{{{_figures(disk.limb_darkening)}}}"),
        ),
        aastex.Variable(
            name="noisePerSignal",
            value=aastex.NoEscape(
                rf"\ensuremath{{{_figures(disk.per_signal, digits=1)}}}"
            ),
        ),
        aastex.Variable(
            name="noiseShare",
            value=aastex.NoEscape(
                rf"{_figures((disk.amplitude / disk.signal).to_value(u.percent))}\%"
            ),
        ),
        # the typical spread of the noise method among the quadrants, and how
        # its noiseless signal compares with the eclipses once the leak is
        # three times that
        aastex.Variable(name="noiseSpread", value=_measured(spread, digits=1)),
        aastex.Variable(name="yearNoise", value=min(k.date.year for _, k in measured)),
        aastex.Variable(
            name="noiseRatioMin",
            value=aastex.NoEscape(rf"{_figures(min(ratios))}\%"),
        ),
        aastex.Variable(
            name="noiseRatioMax",
            value=aastex.NoEscape(rf"{_figures(max(ratios))}\%"),
        ),
        # how much more zirconium the thick focal-plane filter has than the
        # thin one
        aastex.Variable(
            name="filterZirconium",
            value=filters.zirconium["thick"] - filters.zirconium["thin"],
        ),
        # how far from disk center the filters are compared
        aastex.Variable(
            name="filterRadius",
            value=aastex.NoEscape(rf"\ensuremath{{{filters.radius:g}\,R_\odot}}"),
        ),
        # the signal without photon noise at disk center through each filter,
        # and through the thick one beyond the limb
        *(
            aastex.Variable(
                name=f"filterNoiseless{side.capitalize()}",
                value=_measured(filters.line(side).center.mean()),
            )
            for side in ("THIN", "THICK")
        ),
        aastex.Variable(
            name="filterBeyond",
            value=_measured(filters.beyond("THICK").mean(), digits=1),
        ),
        # how much the thick filter passes, relative to the thin one, of the
        # EUV (from the structure of the corona, and as the calibration
        # expects) and of the leak, with its uncertainty, by the noise and by
        # the eclipses; and by the noise, its spread among the quadrants and
        # what each half of the regions gives
        aastex.Variable(
            name="filterEUV",
            value=aastex.NoEscape(
                rf"\ensuremath{{{_figures(attenuation['eclipses'].euv)}}}"
            ),
        ),
        aastex.Variable(
            name="filterTable",
            value=aastex.NoEscape(rf"\ensuremath{{{_figures(filters.euv_table)}}}"),
        ),
        aastex.Variable(
            name="filterLeak",
            value=aastex.NoEscape(rf"\ensuremath{{{leak['noise']}}}"),
        ),
        aastex.Variable(
            name="filterLeakError",
            value=aastex.NoEscape(rf"\ensuremath{{{leak_error['noise']}}}"),
        ),
        aastex.Variable(
            name="filterLeakEclipses",
            value=aastex.NoEscape(rf"\ensuremath{{{leak['eclipses']}}}"),
        ),
        aastex.Variable(
            name="filterLeakEclipsesError",
            value=aastex.NoEscape(rf"\ensuremath{{{leak_error['eclipses']}}}"),
        ),
        aastex.Variable(
            name="filterLeakSpread",
            value=aastex.NoEscape(
                rf"\ensuremath{{{_figures(attenuation['noise'].leak_spread, digits=1)}}}"
            ),
        ),
        *(
            aastex.Variable(
                name=f"filterLeak{half.capitalize()}",
                value=aastex.NoEscape(
                    rf"\ensuremath{{{_figures(filters.attenuation('noise', half).leak)}}}"
                ),
            )
            for half in filters.halves
        ),
        aastex.Variable(
            name="filterLeakShare",
            value=aastex.NoEscape(
                rf"{_figures(attenuation['noise'].leak * 100, digits=1)}\%"
            ),
        ),
        # how much the thick filter would pass, relative to the thin one, of
        # light that crossed the metal: of the EUV, and at most of visible
        # light by each measurement of the optical constants of zirconium
        aastex.Variable(
            name="filterMetalEUV",
            value=aastex.NoEscape(
                rf"\ensuremath{{{_figures(float(filters.metal(filters.wavelength_euv).ndarray))}}}"
            ),
        ),
        aastex.Variable(
            name="filterVisibleShort", value=_measured(filters.visible[0].to(u.um))
        ),
        aastex.Variable(
            name="filterVisibleLong", value=_measured(filters.visible[1].to(u.um))
        ),
        aastex.Variable(
            name="filterMetalQuerry",
            value=aastex.NoEscape(rf"\ensuremath{{{_figures(metal['querry'])}}}"),
        ),
        aastex.Variable(
            name="filterMetalLynch",
            value=aastex.NoEscape(rf"\ensuremath{{{_figures(metal['lynch'])}}}"),
        ),
        aastex.Variable(
            name="filterMetalPalm",
            value=aastex.NoEscape(rf"\ensuremath{{{_figures(metal['palm'])}}}"),
        ),
        aastex.Variable(name="filterMetalReaches", value=_measured(reaches.to(u.um))),
        # the leak with the whole Sun up: the day of the run through the thick
        # filter, how many frames are kept on each side of each of its ends
        # and how many with the shutter closed, how much of the EUV the thick
        # filter passes, and how nearly the two ends of the run agree: in
        # whole rings, in a quadrant of the wing, and the drift of the offset
        # of a quadrant that would make the difference there
        aastex.Variable(
            name="thickFilterDate",
            value=aastex.NoEscape(
                f"{thick_filter.date:%Y} {thick_filter.date:%B} {thick_filter.date.day}"
            ),
        ),
        aastex.Variable(name="thickFilterFrames", value=thick_filter.frames),
        aastex.Variable(
            name="thickFilterClosed", value=whole_archive.closed.shape["time"]
        ),
        aastex.Variable(
            name="thickFilterTransmission",
            value=aastex.NoEscape(
                rf"\ensuremath{{{_figures(thick_filter.transmission())}}}"
            ),
        ),
        aastex.Variable(name="thickFilterEnds", value=_percent(whole_ends)),
        aastex.Variable(
            name="thickFilterEndsQuadrant", value=_percent(whole_ends_quadrant)
        ),
        aastex.Variable(
            name="thickFilterDrift",
            value=_measured(thick_filter.drift(), digits=1),
        ),
        # the leak at disk center, and what it is of the leak the eclipses
        # expect that day
        aastex.Variable(name="thickFilterCenter", value=_measured(whole_center)),
        aastex.Variable(name="thickFilterCenterRatio", value=_percent(whole_ratio)),
        # how much of it the thick filter passes and is taken away with the
        # EUV; with that put back, its share of the signal at disk center and
        # what it is of the leak the eclipses expect; and the scatter of the
        # eclipses about their doubling
        aastex.Variable(
            name="thickFilterPassed",
            value=aastex.NoEscape(rf"{_figures(whole_passed * 100, digits=1)}\%"),
        ),
        aastex.Variable(name="thickFilterShare", value=_percent(whole_share)),
        aastex.Variable(
            name="thickFilterCenterWhole",
            value=aastex.NoEscape(rf"{100 * whole_ratio / (1 - whole_passed):.0f}\%"),
        ),
        aastex.Variable(name="growthScatter", value=_percent(growth.scatter)),
        # the disk through a point spread function fit to it: how far out it
        # is fit, its limb darkening, and the share and the width of its
        # wing, with those of the eclipses; the width only to one figure, since
        # it moves by a tenth of a radius with how much of the EUV the thick
        # filter passes and with how far out the disk is fit
        aastex.Variable(
            name="thickFilterExtent",
            value=aastex.NoEscape(rf"\ensuremath{{{thick_filter.extent:g}\,R_\odot}}"),
        ),
        aastex.Variable(
            name="thickFilterLimbDarkening",
            value=aastex.NoEscape(
                rf"\ensuremath{{{_figures(whole_disk.limb_darkening)}}}"
            ),
        ),
        aastex.Variable(
            name="thickFilterWingShare", value=_percent(whole_disk.psf.eta)
        ),
        aastex.Variable(
            name="thickFilterWingWidth",
            value=aastex.NoEscape(
                rf"\ensuremath{{{_figures(whole_disk.psf.sigma, digits=1)}\,R_\odot}}"
            ),
        ),
        # its wing beyond the limb as a share of disk center, how much it and
        # the EUV vary around the Sun, and how much brighter the fit to the
        # eclipses is there, relative to disk center
        aastex.Variable(
            name="thickFilterWing",
            value=_percent((whole_wing / whole_center).to_value(u.one)),
        ),
        aastex.Variable(name="thickFilterAround", value=_percent(around["leak"])),
        aastex.Variable(name="thickFilterAroundEUV", value=_percent(around["euv"])),
        aastex.Variable(
            name="thickFilterWingExcess", value=_percent(abs(whole_excess))
        ),
        aastex.Variable(
            name="thickFilterWingExcessFar", value=_percent(abs(whole_excess_far))
        ),
        aastex.Variable(
            name="thickFilterBright",
            value=_measured(thick_filter.bright, digits=1),
        ),
        # how much of the fine structure of the flat field it carries, and by
        # how much the flat field steps up beyond the limb
        aastex.Variable(
            name="thickFilterTexture",
            value=aastex.NoEscape(rf"\ensuremath{{{texture:.2f}}}"),
        ),
        aastex.Variable(
            name="thickFilterTextureError",
            value=aastex.NoEscape(rf"\ensuremath{{{texture_error:.2f}}}"),
        ),
        aastex.Variable(
            name="thickFilterFlatStep", value=_percent(flat_step[1] / flat_step[0] - 1)
        ),
        # its pattern across the detector: how much brighter than a round
        # disk the disk is toward the west, and fainter toward the east, and
        # how much fainter it is toward the west just beyond the limb, and
        # brighter toward the east
        aastex.Variable(
            name="thickFilterWest",
            value=_percent(
                thick_filter.ring(response, *thick_filter.pattern, "west") - 1
            ),
        ),
        aastex.Variable(
            name="thickFilterEast",
            value=_percent(
                1 - thick_filter.ring(response, *thick_filter.pattern, "east")
            ),
        ),
        aastex.Variable(
            name="thickFilterWestBeyond",
            value=_percent(
                1 - thick_filter.ring(response, *thick_filter.pattern_wing, "west")
            ),
        ),
        aastex.Variable(
            name="thickFilterEastBeyond",
            value=_percent(
                thick_filter.ring(response, *thick_filter.pattern_wing, "east") - 1
            ),
        ),
        # how much it falls at the edge of the field, what it is just beyond
        # it and far beyond it in the corners of the detector, the most it is
        # in any of them at either end of the run, and what the fit to the
        # eclipses has there
        aastex.Variable(
            name="thickFilterEdgeDrop",
            value=_percent(1 - (whole_edge[1] / whole_edge[0]).to_value(u.one)),
        ),
        aastex.Variable(
            name="thickFilterEdgeOutside", value=_measured(whole_edge[1].to(rate))
        ),
        aastex.Variable(
            name="thickFilterCorner", value=_measured(whole_edge[2].to(rate), digits=1)
        ),
        aastex.Variable(
            name="thickFilterCornerMax", value=_measured(whole_corner_max.to(rate))
        ),
        aastex.Variable(
            name="thickFilterCornerExpected",
            value=_measured(thick_filter.edge(whole_expected.image)[2].to(rate)),
        ),
        # the images without a focal-plane filter: the month of the first, the
        # ring they are compared with the leak in, and how much they have
        # brightened there since the first
        aastex.Variable(
            name="entranceFirst",
            value=aastex.NoEscape(f"{monitor.time[0].datetime:%Y %B}"),
        ),
        aastex.Variable(
            name="entranceRing",
            value=aastex.NoEscape(
                rf"{entrance.ring[0]:g}--{entrance.ring[1]:g}\,\ensuremath{{R_\odot}}"
            ),
        ),
        aastex.Variable(
            name="entranceGrowth",
            value=aastex.NoEscape(_figures((bright[-1] / bright[0]).to_value(u.one))),
        ),
        # the leak against them: since when it dominates the glow before the
        # onset, its mean ratio to them since then and the scatter of that,
        # how much the leak grew meanwhile, and how much higher the ratio was
        # in the first eclipse with an image
        aastex.Variable(name="entranceDominant", value=entrance.dominance),
        aastex.Variable(
            name="entranceSince", value=comparison.dates[first_dominant].year
        ),
        aastex.Variable(
            name="entranceRatio",
            value=aastex.NoEscape(
                rf"\ensuremath{{{_figures(comparison.ratio_mean * 1e7)}"
                r" \times 10^{-7}}"
            ),
        ),
        aastex.Variable(name="entranceScatter", value=_percent(comparison.scatter)),
        aastex.Variable(
            name="entranceGrowthSince",
            value=aastex.NoEscape(
                _figures(
                    (comparison.leak[-1] / comparison.leak[first_dominant]).to_value(
                        u.one
                    )
                )
            ),
        ),
        aastex.Variable(
            name="entranceRatioFirst",
            value=aastex.NoEscape(
                _figures(comparison.ratio[0] / comparison.ratio_mean)
            ),
        ),
        aastex.Variable(name="entranceRatioFirstYear", value=comparison.dates[0].year),
        # the day whose DEMs are shown, the temperature above which plasma
        # counts as hot, and how much of the emission measure of its coronal
        # holes and quiet Sun is hot, as observed and with the leak subtracted
        aastex.Variable(
            name="demDate",
            value=aastex.NoEscape(f"{date_dem:%Y} {date_dem:%B} {date_dem.day}"),
        ),
        aastex.Variable(
            name="hotTemperature",
            value=_measured((10**dems.hot * u.K).to(u.MK)),
        ),
        aastex.Variable(name="hotQuietObserved", value=_percent(shown.quiet_observed)),
        aastex.Variable(
            name="hotQuietCorrected", value=_percent(shown.quiet_corrected)
        ),
        aastex.Variable(name="hotHolesObserved", value=_percent(shown.holes_observed)),
        aastex.Variable(
            name="hotHolesCorrected", value=_percent(shown.holes_corrected)
        ),
        # the most of it before the onset as observed, and the most of it on any
        # day with the leak subtracted
        aastex.Variable(
            name="hotQuietEarly",
            value=_percent(max(s.quiet_observed for s in early)),
        ),
        aastex.Variable(
            name="hotHolesEarly",
            value=_percent(
                max(s.holes_observed for s in early if np.isfinite(s.holes_observed))
            ),
        ),
        aastex.Variable(
            name="hotQuietCorrectedMax",
            value=_percent(max(s.quiet_corrected for s in summaries)),
        ),
        aastex.Variable(
            name="hotHolesCorrectedMax",
            value=_percent(
                max(
                    s.holes_corrected
                    for s in summaries
                    if np.isfinite(s.holes_corrected)
                )
            ),
        ),
        aastex.Variable(name="holesFewest", value=dems.fewest),
        # the side of the bins the DEMs are inverted in
        aastex.Variable(name="demBin", value=_measured(dems.load(date_dem).scale)),
        # how bright the quiet Sun is in 94 Å with the leak subtracted, against
        # what its DEM predicts, in the first and the last eclipse
        aastex.Variable(name="ratioFirst", value=_percent(summaries[0].ratio_94)),
        aastex.Variable(name="ratioLast", value=_percent(summaries[-1].ratio_94)),
    ]
