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
    Each bin of the disk on a clock started by its own 171\,\AA\ edge; a forward model of a
    limb-darkened disk setting behind the atmosphere, seen through a \PSF\ with a sharp core and
    broad wings, plus whatever \EUV\ is left, fit to the frames in which the \EUV\ is gone.
    The frames are fit in level~0, what the camera read: level~1 times the flat field it was divided
    by, plus the dark of the pipeline it was less, so that what adds to the frames on the detector
    adds to them in the fit too.
    The model multiplies the leak by the flat field relative to its value at disk center, as if
    the leak were seen through it as the \EUV\ is.
    \roy{It is not: with the whole Sun up (Section~\ref{sec:IndependentChecks}) the leak carries
    little of the fine structure of the flat field and does not rise with it beyond the limb.
    Give the leak its own pattern across the detector.}
    The dark is the mean of the umbra just after the whole disk has set, rather than minutes
    later, since the offset of each quadrant drifts, with its brightest and faintest \umbraTrim\ of
    frames trimmed, so that a particle hit in one frame is not printed into every frame of its bin.
\item \textbf{Residuals.}
    On the plateau, the frames are brighter than the fit toward the right of the detector in every
    eclipse since \yearOnset, whichever way the edge sweeps the disk, by \plateauGradient\ of the
    leak at disk center per solar radius in the latest (Figure~\ref{fig:residuals}); the earliest
    also show the offsets of the quadrants.
    Just after the \EUV\ is gone the frames are brighter than the fit, most near solar maximum, as if
    some \EUV\ of 94\,\AA\ were still setting; each bin samples it once a frame, at its own phase,
    which stripes the map across the sweep.
    Around the setting, the frames fall below the fit just before it and rise above it just after:
    the disk sets more softly than the error function of the model.
    Off the limb they rise briefly as the disk sets there, with the light of the photosphere
    refracted along the limb of the Earth, which the model leaves out.
    \roy{Find where the gradient comes from: the flat field, which is made for the \EUV, or the
    path of the leak through the instrument.}
\item \textbf{Results.}
    The leak at disk center in \numEclipses\ eclipses from \yearFirst\ to \yearLast: from
    \leakFirst\ to \leakLast, with a doubling time of \doublingTime\ since \yearOnset\
    (Figure~\ref{fig:leakHistory}).
    Its limb darkening, the sharpness of its limb, and the halo beyond it.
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
    The \PSF\ is fit once to the brightest eclipses and held fixed, since in a single eclipse its
    core and wing trade off against each other, though the light they deliver to the disk does not.
    Before \yearOnset\ the leak is too faint to time its setting, which is held at its median since,
    and it lies above the exponential the later eclipses follow.
    One ingress fell during a flare.
\item \textbf{Figures.}
    Still to come: the radial profile of the leak, and the sharpness of its limb.
\end{outline}""")
    result.append(aia_94_leak_paper.figures.ingress())
    result.append(aia_94_leak_paper.figures.residuals())
    result.append(aia_94_leak_paper.figures.leak_history())
    return result
