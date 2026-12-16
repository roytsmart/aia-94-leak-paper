"""
Build the archive of the noise of AIA 94 Å through each of its focal-plane
filters from the level-1 images at JSOC.

The channel has two focal-plane filters, the thin one it normally observes
through and a thick spare. In the routine checks of the spare, every frame
through it is followed by a frame of 304 Å through that channel's own thick
filter, and every such frame carries a band of extra signal across the
middle rows of the detector, about as large as the leak. On 2026 December 3
the channel observed through the spare for an hour and a half while 304 Å
stayed on its thin filter, and no frame of the run has the band.

The archive holds the noise of each group of frames of
:mod:`aia_94_leak_paper.thick_filter`, the consecutive frames through each
filter at each end of the run, accumulated as
:func:`aia_94_leak_paper.noise.accumulate` does a run of the noise archive.
The images of the same frames are in the archive of that module.
"""

import pathlib

from .. import noise, thick_filter

__all__ = [
    "build",
    "filename",
]


def filename(group: str) -> str:
    """
    The file of the archive that holds the noise of a group of frames.

    Parameters
    ----------
    group
        One of :data:`aia_94_leak_paper.thick_filter.groups`.
    """
    return f"aia94_noise_{group.lower()}.fits"


def build(
    cache: pathlib.Path,
    flats: pathlib.Path,
    output: pathlib.Path,
) -> list[pathlib.Path]:
    """
    Write the archive files and return their paths.

    Parameters
    ----------
    cache
        Where the level-1 images and their despike records are kept.
    flats
        Where the flat fields are kept.
    output
        Where to write the archive files.
    """
    output.mkdir(parents=True, exist_ok=True)
    result = []
    for group, records in thick_filter.records(("image", "spikes")).items():
        side = group.split("_")[-1]
        if not noise.usable(records, f"94_{side}"):
            raise ValueError(f"the frames of {group} are not a usable run")
        hdul = noise.accumulate(records, cache, flats)
        hdul[0].header["WAVE_STR"] = (f"94_{side}", "the filter of every frame")
        path = output / filename(group)
        hdul.writeto(path, overwrite=True)
        result.append(path)
    return result
