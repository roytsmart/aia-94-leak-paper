import aastex

import aia_94_leak_paper

__all__ = [
    "eclipses",
]


def eclipses() -> aastex.Section:
    result = aastex.Section("Earth Eclipses")
    result.append(r"""
\begin{outline}
\item \textbf{Eclipse seasons.}
    \SDOCapital\ passes behind the Earth once a day for a few weeks twice a year, and the seasons drift
    earlier from year to year.
\item \textbf{Ingress.}
    The atmosphere absorbs the \EUV\ high above the surface, while the visible disk sets only near
    it, so for a while each part of the disk is seen in visible light alone.
    The 171\,\AA\ channel marks where the \EUV\ has gone (Figure~\ref{fig:ingress}).
\item \textbf{Method.}
    Each bin of the disk on a clock started by its own 171\,\AA\ edge.
    The frames themselves time the setting of the visible disk in each eclipse: near disk center
    it is half set \sunsetEarliest\ to \sunsetLatest\ after the \EUV\ edge, \sunsetDelay\ in the
    median since \yearOnset.
    The leak is read in a window from \windowLead\ to \windowLag\ before that, before much of
    the disk has set, and no sooner than \windowOpens\ after the \EUV\ edge, when the \EUV\ is
    gone, within \windowExtent\ of disk center.
    Two numbers are fit to the frames there: the leak, and a share of the 94\,\AA\ image before the
    edge less the leak in it, whatever \EUV\ is left, which is at most \euvLeftMost\ of the leak
    since \yearOnset.
    In \euvLeftNegative\ of the eclipses the share is less than none, most in the first, where it
    stands for something else in the frames.
    The shape of the leak is not fit.
    Its limb darkening, its \PSF, and its pattern across the disk are those measured with the
    whole Sun up (Section~\ref{sec:IndependentChecks}), the same in every eclipse.
    They enter only through the wing of the part of the disk that has already set, which is
    missing from disk center in the window: \wingLostLeast\ to \wingLostMost\ of the leak, with
    the setting \settingWidth\ wide.
    The frames are read in level~0, what the camera read: level~1 times the flat field it was divided
    by, plus the dark of the pipeline it was less, so that what adds to the frames on the detector
    adds to them in the fit too.
    The dark is the mean of the umbra just after the whole disk has set, rather than minutes
    later, since the offset of each quadrant drifts, with its brightest and faintest \umbraTrim\ of
    frames trimmed, so that a particle hit in one frame is not printed into every frame of its bin.
\item \textbf{Residuals.}
    The pattern of the leak, measured on one day, holds in every eclipse since \yearOnset.
    It brightens along the $x$ axis of the detector by \patternGradient\ of the leak at disk center
    per solar radius, and the gradient left on the plateau of the whole disk, most of it beyond
    the bins that are fit, in the same units, is
    \patternLeft\ on average, with a scatter of \patternLeftScatter\ among the eclipses
    (Figure~\ref{fig:residuals}).
    The earliest also show the offsets of the quadrants.
    Past the window, the shape with the whole Sun up, setting as an error function, is only a
    guide.
    Around the setting, the frames fall below it just before and rise above it just after: the
    disk sets more softly than an error function.
    Off the limb the corona takes longer to go, and the frames rise briefly as the disk sets
    there, with the light of the photosphere refracted along the limb of the Earth.
    None of this reaches the window.
    \roy{A smaller gradient along the $y$ axis is left in most eclipses, brighter toward the south
    of the detector than the pattern. Find whether the pattern of that one day lacks it, with the
    rolls of \SDO, or whether it follows the way the edge sweeps the disk.}
\item \textbf{Results.}
    The leak at disk center in \numEclipses\ eclipses from \yearFirst\ to \yearLast: from
    \leakFirst\ to \leakLast, with a doubling time of \doublingTime\ since \yearOnset\
    (Figure~\ref{fig:leakHistory}).
\item \textbf{Against the noise.}
    The noiseless signal near disk center in the run at noon of each day follows the leak
    (Figure~\ref{fig:leakHistory}).
    Since \yearNoise, when the leak first exceeded three times the spread of the noise method among
    the quadrants (\noiseSpread), the noiseless signal is \noiseRatioMin\ to \noiseRatioMax\ of the
    leak, the fraction falling as the leak grows; before, the leak is too faint for the noise to
    measure.
    Part of the shortfall is expected: a visible photon frees one electron, so the leak does carry
    a little photon noise, a twentieth of what an \EUV\ signal of the same size would.
    \roy{Account for the rest: the rise of the variance per DN with signal, the step in the
    noiseless signal between the quadrants, and the change of the read noise in 2018.}
\item \textbf{Caveats.}
    The shape of the leak is that of one day, \thickFilterDate, and is taken to hold in every
    eclipse.
    Before \yearOnset\ the leak lies above the exponential the later eclipses follow, and it is
    faint enough that what the camera adds while the visible Sun is up may be part of it.
    \roy{Give the eclipses before \yearOnset\ an uncertainty from how the leak read changes as the
    window moves.}
    One ingress fell during a flare.
\item \textbf{Figures.}
    Still to come: the light curve of one ingress near disk center, with the window marked.
\end{outline}""")
    result.append(aia_94_leak_paper.figures.ingress())
    result.append(aia_94_leak_paper.figures.residuals())
    result.append(aia_94_leak_paper.figures.leak_history())
    return result
