import aastex

import aia_94_leak_paper

__all__ = [
    "checks",
]


def checks() -> aastex.Section:
    result = aastex.Section("Independent Checks")
    result.append(r"""
\begin{outline}
\item \textbf{The focal-plane filters.}
    The channel has two focal-plane filters: the thin one it observes through, and a spare with
    \filterZirconium\ more zirconium, in case the thin one develops
    pinholes~\citep{Lemen2012,Boerner2012}.
    On \filterDate, the day after a reset of the instrument, the channel observed through the
    spare all day.
    All but the last of its frames through the spare carry an artifact across the middle rows of
    the detector, so that frame and the first \filterFrames\ frames through the thin filter, which
    began \filterGap\ later, are compared within \filterRadius\ of disk center
    (Figure~\ref{fig:filters}, left).
    There the spare passes \filterEUV\ of the \EUV, evenly across the field, measured from the
    structure of the corona with each measure of the leak below, where the calibration of the
    channel expects \filterTable.
    Of the leak, measured as the part of the signal through the thin filter that the frame through
    the spare lacks beyond the \EUV, it passes $\filterLeakEclipses \pm \filterLeakEclipsesSpread$
    of the leak in the eclipses that bracket the day (Section~\ref{sec:EarthEclipses}), the spread
    among the quadrants of the detector, and $\filterLeak \pm \filterLeakSpread$ of the noiseless
    signal of the frames through the thin filter, which here is \filterNoiseShare\ of the leak in
    the eclipses (Figure~\ref{fig:filters}, right): by either measure, next to none of it.
    Light that crossed the metal of the filter would be attenuated by the extra zirconium by
    $e^{-4\pi k\,\Delta d/\lambda}$, where $k$ is the extinction coefficient of zirconium at the
    wavelength $\lambda$ and $\Delta d$ is the extra thickness.
    For the \EUV\ this is \filterMetalEUV\ with the optical constants of \citet{Henke1993}, as the
    calibration expects.
    From \filterVisibleShort\ to \filterVisibleLong, beyond which the silicon of the detector is
    transparent, it is at most \filterMetalQuerry\ with the optical constants of
    \citet{Querry1987}, \filterMetalLynch\ with those of \citet{Lynch1975}, and \filterMetalPalm\
    with those of the film of \citet{Palm2018}, the least absorbing of them.
    So the leak is visible light that crosses the metal of the thin filter, and that the extra
    zirconium of the spare all but stops.
    \roy{Redo this comparison if the \AIA\ team can take more frames through the spare outside an
    anomaly of the instrument: it rests on a single frame, taken the day after a reset.}
\item \textbf{The leak with the whole Sun up.}
    On \thickFilterDate\ the \AIA\ team ran the channel through the spare for an hour and a half,
    with 304\,\AA, which shares its filter wheel, left on its thin filter, so that no frame of
    the run carries the artifact.
    The \thickFilterFrames\ frames through the thin filter before the run and the \thickFilterFrames\
    after it, less the frames of the run beside them over what the spare passes of the \EUV, are
    the leak with the whole Sun up and nothing setting (Figure~\ref{fig:thickFilter}).
    The frames are compared in level~0, less the dark of the camera, the mean of \thickFilterClosed\
    frames it took with its shutter closed that week, each over the flat field of its filter, so
    that the \EUV\ cancels; the spare passes \thickFilterTransmission\ of it, by the fine structure
    of the active regions, which the leak lacks.
    The two ends of the run, an hour and a half apart, give the same leak to within
    \thickFilterEnds\ in whole rings about disk center.
    In a single quadrant of the wing they differ by up to \thickFilterEndsQuadrant, as a drift of
    \thickFilterDrift\ in its offset between the frames through the two filters would make them.
    At disk center the leak is \thickFilterCenter, \thickFilterShare\ of the signal there, and
    \thickFilterCenterRatio\ of the leak of the last eclipse carried on at its doubling time; the
    rest is what the spare passes of the leak, or the eclipses reading high.
    A disk darkened toward the limb, with a coefficient of \thickFilterLimbDarkening, through a \PSF\
    of the kind fit to the eclipses (Section~\ref{sec:EarthEclipses}) follows it out to
    \thickFilterExtent, with \thickFilterWingShare\ of its light in a wing
    \thickFilterWingWidth\ wide, where the eclipses give \eclipsesWingShare\ and \eclipsesWingWidth.
    \roy{The width trades off against what the spare passes of the \EUV, since the corona is bright
    just beyond the limb, and against how far out the disk is fit; give both an uncertainty.}
    Just beyond the limb the leak is \thickFilterWing\ of what it is at disk center, and farther out
    it varies by \thickFilterAround\ around the Sun, not much more than the two ends differ in a
    quadrant, where the corona varies by \thickFilterAroundEUV.
    The leak is not seen through the flat field as the \EUV\ is.
    It carries $\thickFilterTexture \pm \thickFilterTextureError$ of the fine structure of the flat
    field, by the scatter among the quadrants.
    Beyond the limb, where the flat field steps up by \thickFilterFlatStep, it does not rise with
    it; the fit to the eclipses, which multiplies the leak by the flat field, is
    \thickFilterWingExcess\ too bright there for its disk center.
    It has a pattern of its own (Figure~\ref{fig:thickFilter}, top right), with a step where two
    amplifiers meet: the disk is \thickFilterWest\ brighter than a round one toward the west and
    \thickFilterEast\ fainter toward the east.
    The pattern turns over at the limb, at both ends of the run.
    Just beyond it the leak is \thickFilterWestBeyond\ fainter toward the west and
    \thickFilterEastBeyond\ brighter toward the east, so the pattern is not how the detector
    answers light, which would carry on across the limb.
    \roy{The pattern turns over by less in the bins where the corona is faintest; find how
    much of it is \EUV\ left over beside the active regions at the limb.}
    At the edge of the field of the telescope it falls by \thickFilterEdgeDrop, to
    \thickFilterEdgeOutside, and fades in the corners of the detector to \thickFilterCorner, which
    the drift of the offsets leaves hardly measured, and to no more than \thickFilterCornerMax\ in
    any of them at either end of the run, where the wing of the fit to the eclipses has
    \thickFilterCornerExpected.
    \roy{Give the fit to the eclipses the shape of the leak measured here, with the edge of the
    field and without the flat field. The pattern cannot take the place of the flat field as it
    is, since no one map times the disk and its wing turns over at the limb: find what makes it,
    and check against the plateaus of the eclipses that it holds over the years.}
    \roy{The size of the leak here rests on how much of it the spare passes; bound that with a
    run through the spare during an eclipse.}
\item \textbf{The entrance filters.}
    The zirconium entrance filters of the channel pass enough visible light to image the
    photosphere, and \AIA\ monitors them with images taken without a focal-plane
    filter~\citep{Boerner2012}.
    Without one, the light of both halves of the aperture of the 94 and 304\,\AA\ telescope reaches
    the detector: such an image records the visible light that reaches the focal-plane filter.
    The images show the photosphere, darkened toward the limb and with its sunspots, and also
    arcs and streaks of light that are not on the Sun and change over the years
    (Figure~\ref{fig:entrance}, top).
    One a month since the first, in \entranceFirst, they brightened by a factor of \entranceGrowth\
    in the ring at \entranceRing, measured by the median of its bins, which stays in the linear
    range of the camera (Figure~\ref{fig:entrance}, bottom left).
    In every eclipse since \entranceSince, once the leak in that ring was \entranceDominant\ times
    its mean before \yearOnset, it has been \entranceRatio\ of the brightness of these images there,
    with a scatter of \entranceScatter, while it grew by a factor of \entranceGrowthSince\
    (Figure~\ref{fig:entrance}, bottom right).
    Before, the ratio was higher, \entranceRatioFirst\ times as high in \entranceRatioFirstYear,
    when the leak was mostly the faint glow seen before the onset.
    So the leak grows because the entrance filters pass more and more visible light, of which the
    focal-plane filter passes a constant part.
    \roy{The images look more limb-darkened than the model of the leak; compare the radial
    profiles.}
    \roy{The arcs and streaks cross the ring; show that the ratio does not depend on the
    statistic of the ring, and find where they come from.}
\item \textbf{The other channels.}
    The 304\,\AA\ channel shares the telescope, the \CCD, and the visible light that reaches the
    focal-plane filter, but has no leak, so the leak passes the zirconium focal-plane filter of
    94\,\AA\ and not the aluminum one of 304\,\AA.
    What the noise says, and cannot say, about the 131, 171, 193, 211, and 335\,\AA\ channels.
\end{outline}""")
    result.append(aia_94_leak_paper.figures.filters())
    result.append(aia_94_leak_paper.figures.thick_filter())
    result.append(aia_94_leak_paper.figures.entrance())
    return result
