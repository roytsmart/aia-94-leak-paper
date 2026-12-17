import itertools

import aastex
import astropy.units as u
import matplotlib.patches
import matplotlib.pyplot as plt
import numpy as np

import aia_94_leak_paper

__all__ = [
    "filters",
]

_near = 0.5
"""The regions drawn against the line of their noise lie within this distance of disk center, in solar radii."""


def filters() -> aastex.FigureStar:
    """
    The signal through the thick focal-plane filter relative to that through
    the thin one, the noise of both against their signal, and how much of the
    leak the thick filter passes.
    """
    module = aia_94_leak_paper.filters
    noise = aia_94_leak_paper.noise
    thin = module.run("START_THIN")
    axes = ("y", "x")
    r = thin.r.ndarray_aligned(axes)
    position = thin.position
    x, y = position.x.ndarray, position.y.ndarray
    dx, dy = x[1] - x[0], y[1] - y[0]
    extent = [x[0] - dx / 2, x[-1] + dx / 2, y[0] - dy / 2, y[-1] + dy / 2]
    signal, variance = (
        {
            side: function(side).ndarray_aligned(axes).to_value(unit)
            for side in ("THIN", "THICK")
        }
        for function, unit in ((module.signal, u.DN), (module.variance, u.DN**2))
    )

    fig, (left, middle, right) = plt.subplots(
        ncols=3,
        figsize=(aastex.text_width_inches, 2.4),
        constrained_layout=True,
        gridspec_kw={"width_ratios": [1.15, 1, 1]},
    )

    # the signal through the thick filter over that through the thin one,
    # where there is signal enough to see it
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(r < 1.25, signal["THICK"] / signal["THIN"], np.nan)
    im = left.imshow(
        ratio,
        origin="lower",
        extent=extent,
        cmap="viridis",
        vmin=0,
        vmax=0.7,
        interpolation="none",
    )
    left.add_patch(
        matplotlib.patches.Circle(
            (0, 0), 1, fill=False, color="white", linewidth=0.5, linestyle="dotted"
        )
    )
    left.set_xlim(-1.3, 1.3)
    left.set_ylim(-1.3, 1.3)
    left.set_xlabel(r"$x$ ($R_\odot$)", fontsize=8)
    left.set_ylabel(r"$y$ ($R_\odot$)", fontsize=8)
    bar = fig.colorbar(im, ax=left, shrink=0.75, pad=0.03)
    bar.set_label("signal, thick / thin", fontsize=8)
    bar.ax.tick_params(labelsize=7)

    # the variance the light adds to the read noise against the signal of
    # each region near disk center, with the line of each filter, the mean
    # of the quadrants, and where it leaves zero
    styles = {
        "THIN": {"color": "tab:blue", "label": "thin filter"},
        "THICK": {"color": "tab:orange", "label": "thick filter"},
    }
    top = 7
    for side, style in styles.items():
        where = r < _near
        middle.plot(
            signal[side][where],
            variance[side][where],
            ".",
            markersize=2.5,
            alpha=0.5,
            markeredgewidth=0,
            color=style["color"],
        )
        line = module.line(side)
        center = line.center.to_value(u.DN).mean()
        s = np.array([center, top])
        middle.plot(
            s,
            line.slope.mean() * (s - center),
            linewidth=1,
            **style,
        )
    middle.set_xlim(0, top)
    middle.set_ylim(-0.15, 3.6)
    middle.axhline(0, color="black", linewidth=0.5)
    middle.set_xlabel("signal (DN per frame)", fontsize=8)
    middle.set_ylabel(r"variance $-$ read noise (DN$^2$)", fontsize=8)
    middle.legend(fontsize=6.5, loc="upper left", handlelength=1.5, frameon=False)

    # how much of the leak the thick filter passes, by each measure: the
    # median of each ring, and the spread of the medians among the quadrants
    quadrants = [quadrant.ndarray_aligned(axes) for quadrant in noise.quadrants(thin)]
    styles = {
        "noise": {"color": "black", "label": "from the noise"},
        "eclipses": {
            "color": "0.5",
            "mfc": "white",
            "label": "from the eclipses",
        },
    }
    offset = {"noise": 0.01, "eclipses": -0.01}
    edges = np.arange(0, module.radius + 1e-9, 0.1)
    right.axhline(1, color="black", linestyle="dashed", linewidth=0.8, label="passed")
    right.axhline(0, color="black", linewidth=0.8, label="stopped")
    for measure in module.measures:
        passed = module.passed(measure).ndarray_aligned(axes)
        median, spread = [], []
        for lo, hi in itertools.pairwise(edges):
            ring = (r >= lo) & (r < hi)
            median.append(np.median(passed[ring]))
            spread.append(
                np.std([np.median(passed[ring & q]) for q in quadrants], ddof=1)
            )
        right.errorbar(
            (edges[:-1] + edges[1:]) / 2 + offset[measure],
            median,
            spread,
            fmt="o",
            markersize=3,
            elinewidth=0.6,
            **styles[measure],
        )
    right.set_xlim(0, module.radius)
    right.set_ylim(-0.1, 1.1)
    right.set_xlabel(r"radius ($R_\odot$)", fontsize=8)
    right.set_ylabel("leak, thick / thin", fontsize=8)
    right.legend(
        fontsize=6.5,
        loc="center right",
        handlelength=1.5,
        labelspacing=0.3,
        frameon=False,
    )
    for ax in (left, middle, right):
        ax.tick_params(labelsize=7)

    figure = aastex.FigureStar("fig:filters", position="!htb")
    figure.append(aastex.NoEscape(r"\centering"))
    figure.add_fig(fig, width=aastex.NoEscape(r"\textwidth"))
    figure.add_caption(
        aastex.NoEscape(rf"""
The two focal-plane filters of 94\,\AA\ on \thickFilterDate: the \thickFilterFrames\ frames
through each of them at each end of the run through the thick one, in regions of
${module.region} \times {module.region}$ pixels.
Left: the signal through the thick filter over that through the thin one.
Where the quiet Sun is faint in the \EUV, most of the signal through the thin filter is the leak,
and little of it is left.
Middle: the variance the light adds to the read noise against the signal, in the regions within
{_near:g}\,$R_\odot$ of disk center (points), and the line fit to them through each filter, the
mean of the quadrants of the detector (lines).
Each line starts from zero at the part of the signal that carries no photon noise, which is the leak.
Right: how much of the leak the thick filter passes relative to the thin one, within
\filterRadius\ of disk center, from that noise (filled; Section~\ref{{sec:PhotonNoise}}), and from
the signals through the two filters and the leak the eclipses expect that day (open;
Section~\ref{{sec:EarthEclipses}}).
The median of each ring of $0.1\,R_\odot$ (points), the spread of the medians among the quadrants
(bars), and what it would be if the thick filter stopped the leak (solid) or passed all of it
(dashed).""")
    )
    return figure
