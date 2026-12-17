"""
How much of the leak each of the focal-plane filters of AIA 94 Å passes:
the thick filter stops nearly all of it, as its extra zirconium would.
"""

from ._archive import archive, run, sha256, url, version
from ._build import build, filename
from ._model import (
    Attenuation,
    Line,
    attenuation,
    beyond,
    euv_table,
    halves,
    line,
    measures,
    metal,
    metal_reaches,
    metal_visible,
    outside,
    passed,
    radius,
    region,
    signal,
    tables,
    uncertainty,
    variance,
    visible,
    wavelength_euv,
    zirconium,
)

__all__ = [
    "Attenuation",
    "Line",
    "archive",
    "attenuation",
    "beyond",
    "build",
    "euv_table",
    "filename",
    "halves",
    "line",
    "measures",
    "metal",
    "metal_reaches",
    "metal_visible",
    "outside",
    "passed",
    "radius",
    "region",
    "run",
    "sha256",
    "signal",
    "tables",
    "uncertainty",
    "url",
    "variance",
    "version",
    "visible",
    "wavelength_euv",
    "zirconium",
]
