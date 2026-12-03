import aastex

__all__ = [
    "correction",
]


def correction() -> aastex.Section:
    result = aastex.Section("A Correction")
    result.append(r"""
\begin{outline}
\item \textbf{Model.}
    A limb-darkened disk seen through the \PSF\ of the leak, scaled by an amplitude interpolated
    between eclipses and divided by the flat field at disk center: flat fielded, the leak keeps the
    shape the eclipses measure.
\item \textbf{A table.}
    One row per epoch between eclipses, in the layout of the degradation table of \AIA: valid
    between two times, for a channel and its focal-plane filter, in a version of the table.
    Each row gives the leak at disk center in level 1 at the start of the epoch, how fast it
    changes, its uncertainty, the limb darkening, and the \PSF, all from the fits of
    Section~\ref{sec:EarthEclipses}.
    Through the thick focal-plane filter, the leak is that through the thin one times what the
    spare passes (Section~\ref{sec:IndependentChecks}).
    This package writes the table, which gives back the leak of every eclipse, and publishes each
    version as a release of its repository.
\item \textbf{Uncertainty.}
    In the table, the scatter of the eclipses about the exponential since \yearOnset, and before it
    also how far each eclipse lies above the exponential.
    Still to add: the spread between the methods.
\item \textbf{Keeping it current.}
    Two eclipse seasons a year measure the leak as it grows, and each is followed by a new version
    of the table.
    \texttt{aiapy}~\citep{Barnes2020} applies it, before the correction for degradation, since the
    leak is not degraded \EUV.
    \roy{Cite the version of \texttt{aiapy} that applies the table once it is released.}
\end{outline}""")
    return result
