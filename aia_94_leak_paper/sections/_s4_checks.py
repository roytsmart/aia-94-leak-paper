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
    The routine checks of the spare move 304\,\AA, which shares its filter wheel, to its own thick
    filter too, and every frame of them carries an artifact across the middle rows of the detector,
    about as large as the leak.
    On \thickFilterDate\ the \AIA\ team ran the channel through the spare for an hour and a half
    with 304\,\AA\ left on its thin filter, and no frame of the run carries the artifact.
    The \thickFilterFrames\ frames through each filter at each end of the run are compared within
    \filterRadius\ of disk center (Figure~\ref{fig:filters}, left).
    The variance that the light of a region adds to the read noise grows with its \EUV\ at the same
    slope through either filter, and starts from zero at the signal that carries no photon noise, the
    leak (Section~\ref{sec:PhotonNoise}): at disk center, \filterNoiselessThin\ per frame through
    the thin filter and \filterNoiselessThick\ through the spare (Figure~\ref{fig:filters}, middle).
    So the spare passes $\filterLeak \pm \filterLeakError$ of the leak, much the same from disk
    center to the limb (Figure~\ref{fig:filters}, right).
    The uncertainty is the spread among the quadrants of the detector, \filterLeakSpread, in
    quadrature with the zero of the signal, since the same line gives \filterBeyond\ per frame
    beyond the limb, where there is next to no leak for the spare to pass, and with half the
    difference between the fainter half of the regions, which gives \filterLeakFaint, and the
    brighter, which gives \filterLeakBright.
    The eclipses are consistent with this, though a weaker test.
    Measured as the part of the signal through the thin filter that the frames through the spare
    lack beyond the \EUV, against the leak of the last eclipse carried on to the day at its doubling
    time (Section~\ref{sec:EarthEclipses}), the spare passes
    $\filterLeakEclipses \pm \filterLeakEclipsesError$ of it, where the uncertainty is the spread
    among the quadrants in quadrature with the scatter of the eclipses about their doubling,
    \growthScatter.
    It passes \filterEUV\ of the \EUV, measured from the structure of the corona in the same fit,
    where the calibration of the channel expects \filterTable.
    Light that crossed the metal of the filter would be attenuated by the extra zirconium by
    $e^{-4\pi k\,\Delta d/\lambda}$, where $k$ is the extinction coefficient of zirconium at the
    wavelength $\lambda$ and $\Delta d$ is the extra thickness.
    For the \EUV\ this is \filterMetalEUV\ with the optical constants of \citet{Henke1993}, as the
    calibration expects.
    From \filterVisibleShort\ to \filterVisibleLong, beyond which the silicon of the detector is
    transparent, it is at most \filterMetalQuerry\ with the optical constants of
    \citet{Querry1987}, \filterMetalLynch\ with those of \citet{Lynch1975}, and \filterMetalPalm\
    with those of the film of \citet{Palm2018}, the least absorbing of them and the only ones by
    which the metal passes as much as the spare does, at wavelengths beyond \filterMetalReaches.
    So the leak is visible light that crosses the metal of the thin filter, and the extra
    zirconium of the spare stops nearly all of it.
    \roy{The spare passes more than the first two constants allow, by about twice its uncertainty.
    If that holds up, find whether the zirconium of the filters is as clear as the film, which
    would make the leak mostly red light, or whether a little of the leak goes around the metal.}
\item \textbf{The leak with the whole Sun up.}
    The \thickFilterFrames\ frames through the thin filter before that run and the
    \thickFilterFrames\ after it, less the frames of the run beside them over what the spare passes
    of the \EUV, are the leak with the whole Sun up and nothing setting
    (Figure~\ref{fig:thickFilter}).
    The frames are compared in level~0, less the dark of the camera, the mean of \thickFilterClosed\
    frames it took with its shutter closed that week, each over the flat field of its filter, so
    that the \EUV\ cancels; the spare passes \thickFilterTransmission\ of it, by the fine structure
    of the active regions, which the leak lacks.
    The two ends of the run, an hour and a half apart, give the same leak to within
    \thickFilterEnds\ in whole rings about disk center.
    The offset of each quadrant drifts between the frames through the two filters, by up to
    \thickFilterDrift, read in the corners of the detector, beyond the edge of the field; with the
    drift taken out, the two ends agree in each quadrant of the wing to
    \thickFilterEndsQuadrant.
    At disk center this leak is \thickFilterCenter, \thickFilterCenterRatio\ of that of the last
    eclipse carried on at its doubling time.
    What the spare passes of the leak, by its noise, is taken away with the \EUV, which takes
    about \thickFilterPassed\ off the leak here and leaves its shape.
    Put back, the leak is \thickFilterShare\ of the signal at disk center, and
    \thickFilterCenterWhole\ of that of the eclipses, which scatter by \growthScatter\ about their
    doubling.
    A disk darkened toward the limb, with a coefficient of \thickFilterLimbDarkening, through a \PSF\
    with a sharp core and a broad Gaussian wing follows it out to
    \thickFilterExtent, with \thickFilterWingShare\ of its light in a wing
    \thickFilterWingWidth\ wide.
    This is the shape the eclipses are read with (Section~\ref{sec:EarthEclipses}).
    \roy{The width trades off against what the spare passes of the \EUV, since the corona is bright
    just beyond the limb, and against how far out the disk is fit; give both an uncertainty.}
    Just beyond the limb the leak is \thickFilterWing\ of what it is at disk center, and farther out
    it varies by \thickFilterAround\ around the Sun, several times what the two ends differ by in
    a quadrant, where the corona varies by \thickFilterAroundEUV.
    The leak is not seen through the flat field as the \EUV\ is.
    It carries $\thickFilterTexture \pm \thickFilterTextureError$ of the fine structure of the flat
    field, by the scatter among the quadrants.
    Beyond the limb, where the flat field steps up by \thickFilterFlatStep, it does not rise with
    it.
    It has a pattern of its own (Figure~\ref{fig:thickFilter}, top right), with a step where two
    amplifiers meet: the disk is \thickFilterWest\ brighter than a round one toward the west and
    \thickFilterEast\ fainter toward the east.
    The pattern leaves out the places where the \EUV\ is brighter than \thickFilterBright, which hold
    the sunspots of the day and the active regions, whose \EUV\ changed between the frames; what is
    around them fills the gaps.
    The pattern turns over at the limb, at both ends of the run.
    Just beyond it the leak is \thickFilterWestBeyond\ fainter toward the west and
    \thickFilterEastBeyond\ brighter toward the east, so the pattern is not how the detector
    answers light, which would carry on across the limb.
    The disk through its \PSF\ has this pattern on the disk, and is as round as its wing beyond
    the limb, where for its disk center it is within \thickFilterWingExcess\ of the leak just
    beyond the limb and \thickFilterWingExcessFar\ farther out.
    \roy{The pattern turns over by less in the bins where the corona is faintest, so some of it is
    \EUV\ left over beside the active regions at the limb. Twice a year \SDO\ rolls through a full
    circle, and the corona turns on the detector while the leak does not: measure the pattern
    beyond the limb, and check it on the disk, with the rolls.}
    At the edge of the field of the telescope it falls by \thickFilterEdgeDrop, to
    \thickFilterEdgeOutside, and fades in the corners of the detector to \thickFilterCorner, which
    the drift of the offsets leaves hardly measured, and to no more than \thickFilterCornerMax\ in
    any of them at either end of the run, where the wing of the disk through its \PSF\ has
    \thickFilterCornerExpected.
    \roy{Give the correction the edge of the field, and find what makes the pattern.}
    \roy{Check what the spare passes of the leak with a run through it during an eclipse, where the
    leak is seen alone.}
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
    The eclipses read the leak at disk center, and its shape with the whole Sun up carries it to
    the ring.
    In every eclipse since \entranceSince, once the leak in that ring was \entranceDominant\ times
    its mean before \yearOnset, it has been \entranceRatio\ of the brightness of these images there,
    with a scatter of \entranceScatter, while it grew by a factor of \entranceGrowthSince\
    (Figure~\ref{fig:entrance}, bottom right).
    Before, the ratio was higher, \entranceRatioFirst\ times as high in \entranceRatioFirstYear,
    when the leak lay above the exponential the later eclipses follow
    (Section~\ref{sec:EarthEclipses}).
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
