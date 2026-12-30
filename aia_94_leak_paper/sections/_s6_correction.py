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
    between eclipses in the units of the detector, where the leak grows smoothly, and divided by
    the flat field at disk center.
    \roy{Give the correction the shape of the leak in level~1 too: its pattern across the disk
    (Section~\ref{sec:IndependentChecks}) over the flat field, which it leaves out, and nothing
    beyond the edge of the field.}
    Level 1 changes its flat field a few times a year, and at each change the leak in level 1
    steps by the ratio of the flat fields at disk center.
\item \textbf{A table.}
    Rows in the layout of the degradation table of \AIA: valid between two times, for a channel
    and its focal-plane filter, in a version of the table.
    A row ends at each eclipse and wherever level 1 changes its flat field, read from the flat
    field each image of level 1 names.
    Each row gives the leak at disk center in level 1 at its start, how fast it changes, its
    uncertainty, the limb darkening, the \PSF, and the flat field: the leak from the eclipses
    (Section~\ref{sec:EarthEclipses}) and its shape from the whole Sun up
    (Section~\ref{sec:IndependentChecks}).
    Through the thick focal-plane filter, the leak is that through the thin one times what the
    spare passes (Section~\ref{sec:IndependentChecks}), and no less than zero.
    This package writes the table, which gives back the leak of every eclipse, and publishes each
    version as a release of its repository.
\item \textbf{Uncertainty.}
    In the table, the scatter of the eclipses about the exponential since \yearOnset, and before it
    also how far each eclipse lies above the exponential; through the thick filter, also the
    uncertainty of what the spare passes.
    Still to add: the spread between the methods.
\item \textbf{Keeping it current.}
    Two eclipse seasons a year measure the leak as it grows, and each is followed by a new version
    of the table, as is each new flat field.
    The table is meant for \texttt{aiapy}~\citep{Barnes2020}, to be applied before the correction
    for degradation, since the leak is not degraded \EUV.
    \roy{Cite the version of \texttt{aiapy} that applies the table once it is released.}
\end{outline}""")
    return result
