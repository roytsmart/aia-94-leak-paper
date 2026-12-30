import itertools

import aastex
import astropy.units as u
import matplotlib.patches
import matplotlib.pyplot as plt
import numpy as np

import aia_94_leak_paper

__all__ = [
    "ring_around",
    "thick_filter",
]

ring_around: tuple[float, float] = (1.2, 1.4)
"""The ring the leak and the EUV are followed around the Sun in, in solar radii."""


def thick_filter() -> aastex.FigureStar:
    """
    The leak with the whole Sun up, from the frames through the thin
    focal-plane filter less those through the thick one beside them: its
    image, its pattern across the detector, and its profiles against the
    model of the eclipses.
    """
    module = aia_94_leak_paper.thick_filter
    rate = u.DN / u.s
    axes = ("y", "x")
    image = module.leak()
    disk = module.disk()
    expected = module.expected()
    position = image.position
    x, y = position.x.ndarray, position.y.ndarray
    dx, dy = x[1] - x[0], y[1] - y[0]
    extent = [x[0] - dx / 2, x[-1] + dx / 2, y[0] - dy / 2, y[-1] + dy / 2]
    leak = image.detector.ndarray_aligned(axes).to_value(rate)
    center = module.ring(image.detector, 0, 0.1).to_value(rate)

    # the edge of the field of the telescope, in solar radii about its center
    archive = module.load()
    radius = archive.radius
    field = [
        float((getattr(archive.field, a) - getattr(archive.center, a)) / radius)
        for a in ("x", "y")
    ]
    edge = (image.edge / (archive.binning * u.pix)).to_value(u.one) / radius

    fig, axs = plt.subplots(
        nrows=2,
        ncols=3,
        figsize=(aastex.text_width_inches, 4.5),
        constrained_layout=True,
    )

    def outline(ax, color):
        ax.add_patch(
            matplotlib.patches.Circle(
                (0, 0), 1, fill=False, color=color, linewidth=0.4, linestyle="dotted"
            )
        )
        ax.add_patch(
            matplotlib.patches.Circle(
                field,
                edge,
                fill=False,
                color=color,
                linewidth=0.4,
                linestyle="dashed",
            )
        )
        ax.set_xlim(extent[0], extent[1])
        ax.set_ylim(extent[2], extent[3])
        ax.set_xticks([])
        ax.set_yticks([])

    # the leak, whole and stretched to its wing
    stretches = [
        (1.1 * center, "leak (DN s$^{-1}$)"),
        (0.2 * center, "the same, stretched"),
    ]
    for ax, (top, label) in zip(axs[0, :2], stretches):
        im = ax.imshow(
            leak,
            origin="lower",
            extent=extent,
            cmap="inferno",
            vmin=0,
            vmax=top,
            interpolation="none",
        )
        outline(ax, "white")
        bar = fig.colorbar(im, ax=ax, shrink=0.8, pad=0.03, aspect=24)
        bar.set_label(label, fontsize=8)
        bar.ax.tick_params(labelsize=7)

    # its pattern across the detector
    ax = axs[0, 2]
    ax.set_facecolor("0.85")
    im = ax.imshow(
        module.response().ndarray_aligned(axes),
        origin="lower",
        extent=extent,
        cmap="RdBu_r",
        vmin=0.8,
        vmax=1.2,
        interpolation="none",
    )
    outline(ax, "0.3")
    bar = fig.colorbar(im, ax=ax, shrink=0.8, pad=0.03, aspect=24)
    bar.set_label("leak / round disk", fontsize=8)
    bar.ax.tick_params(labelsize=7)

    # the profile about the center of the disk, inside the field
    ax = axs[1, 0]
    edges = np.concatenate([np.arange(0, 0.95, 0.05), np.arange(0.95, 1.5, 0.025)])
    middle = (edges[:-1] + edges[1:]) / 2

    def profile(a):
        return [
            u.Quantity(module.ring(a, lo, hi)).to_value(rate)
            for lo, hi in itertools.pairwise(edges)
        ]

    ax.plot(
        middle,
        profile(image.detector),
        ".",
        color="black",
        markersize=2.5,
        label="leak",
    )
    ax.plot(
        middle,
        profile(disk.image),
        color="tab:red",
        linewidth=0.8,
        label="disk fit to it",
    )
    ax.plot(
        middle,
        profile(expected.image),
        color="tab:blue",
        linewidth=0.8,
        linestyle="dashed",
        label="at the leak of the eclipses",
    )
    ax.set_yscale("log")
    ax.set_xlim(0, edges[-1])
    ax.set_ylim(0.04 * center, 1.4 * center)
    ax.set_xlabel(r"radius ($R_\odot$)", fontsize=8)
    ax.set_ylabel(r"DN s$^{-1}$", fontsize=8)
    ax.legend(fontsize=6, loc="lower left", frameon=False, handlelength=1.5)

    # across the edge of the field, into the corners of the detector
    ax = axs[1, 1]
    step = 2 * archive.binning * u.pix
    inner = np.arange(-20, 28) * step + image.edge
    inner = inner[inner + step < image.distance.max().ndarray]

    def across(a):
        return [
            u.Quantity(module.annulus(a, lo, lo + step)).to_value(rate) for lo in inner
        ]

    distance = (inner + step / 2).to_value(u.pix)
    ax.plot(
        distance,
        across(image.detector),
        ".",
        color="black",
        markersize=2.5,
        label="leak",
    )
    ax.plot(distance, across(image.euv), color="0.55", linewidth=0.8, label="EUV")
    ax.plot(
        distance,
        across(expected.image),
        color="tab:blue",
        linewidth=0.8,
        linestyle="dashed",
    )
    ax.axvline(
        image.edge.to_value(u.pix), color="0.4", linewidth=0.5, linestyle="dashed"
    )
    ax.axhline(0, color="0.6", linewidth=0.5)
    ax.set_xlim(distance[0], distance[-1])
    ax.set_ylim(-0.01 * center, 0.2 * center)
    ax.set_xlabel("distance from the center of the field (pixels)", fontsize=8)
    ax.set_ylabel(r"DN s$^{-1}$", fontsize=8)
    ax.legend(fontsize=6, loc="upper right", frameon=False, handlelength=1.5)

    # around the Sun beyond the limb
    ax = axs[1, 2]
    angle, wing = module.around(image.detector, *ring_around)
    _, euv = module.around(image.euv, *ring_around)
    start, end = (
        module.around(module.leak(e).detector, *ring_around)[1].to_value(rate)
        for e in module.ends
    )
    ax.fill_between(angle, start, end, color="black", alpha=0.2, linewidth=0)
    ax.plot(
        angle,
        wing.to_value(rate),
        ".-",
        color="black",
        markersize=3,
        linewidth=0.8,
        label="leak",
    )
    ax.plot(
        angle,
        euv.to_value(rate),
        ".-",
        color="0.55",
        markersize=3,
        linewidth=0.8,
        label="EUV",
    )
    ax.set_xlim(-180, 180)
    ax.set_xticks([-180, -90, 0, 90, 180])
    ax.set_ylim(0, None)
    ax.set_xlabel("angle about disk center (degrees)", fontsize=8)
    ax.set_ylabel(r"DN s$^{-1}$", fontsize=8)
    ax.legend(fontsize=6, loc="upper center", frameon=False, handlelength=1.5)
    for ax in axs[1]:
        ax.tick_params(labelsize=7)

    lo, hi = ring_around
    figure = aastex.FigureStar("fig:thickFilter", position="!htb")
    figure.append(aastex.NoEscape(r"\centering"))
    figure.add_fig(fig, width=aastex.NoEscape(r"\textwidth"))
    figure.add_caption(
        aastex.NoEscape(rf"""
The leak with the whole Sun up, on \thickFilterDate: the \thickFilterFrames\ frames through the thin
focal-plane filter before a run through the thick one and the \thickFilterFrames\ after it, less the
frames of the run beside them over the \thickFilterTransmission\ of the \EUV\ the thick filter passes,
in level~0, averaged over $16 \times 16$ pixels.
What the thick filter passes of the leak is subtracted with the \EUV, so the leak is drawn about
\thickFilterPassed\ too small.
Top left and middle: the leak, and the same stretched to its wing; the dotted circle is the limb
and the dashed one the edge of the field of the telescope.
The dark spots at the active regions are \EUV\ that changed between the frames.
Top right: the leak over the round disk fit to it, smoothed within each quadrant of the detector
and on each side of the limb, without the places where the \EUV\ is brighter than
\thickFilterBright.
Bottom left: the median of the leak in rings about disk center, inside the field (points), the
limb-darkened disk through a \PSF\ fit to it (red), and the same disk at the leak of the last
eclipse carried to the day at its doubling time, with the pattern on the disk (dashed).
Bottom middle: the same in annuli about the center of the field, across its edge (dashed line)
into the corners of the detector, with the \EUV\ (gray).
Bottom right: the leak and the \EUV\ around the Sun at {lo:g} to {hi:g}\,$R_\odot$, against the
angle from the $x$ axis of the detector; the band lies between the two ends of the run.""")
    )
    return figure
