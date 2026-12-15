"""
The figures of this article, each a factory function returning an
:class:`aastex.Figure`.
"""

from ._dems import dems
from ._entrance import entrance
from ._filters import filters
from ._ingress import date_ingress, ingress, times_ingress
from ._leak_history import leak_history
from ._noise import noise
from ._residuals import dates_residuals, residuals
from ._switches import ring_around, switches

__all__ = [
    "date_ingress",
    "dates_residuals",
    "dems",
    "entrance",
    "filters",
    "ingress",
    "leak_history",
    "noise",
    "residuals",
    "ring_around",
    "switches",
    "times_ingress",
]
