"""
Project-wide matplotlib style for the ghost repo.

Usage::

    from src import ghost_style
    ghost_style.use()

``use()`` registers the ghost colormaps and applies ``ghost.mplstyle`` (next
to this file) by absolute path, so it works from any working directory and
from notebooks. It is idempotent: calling it again, or re-running a notebook
cell, does not raise.

Colormaps (each also registered as ``<name>_r``):

* ``ghost_winter``  : sequential, 21 cm intensity maps (light to dark).
* ``ghost_ember``   : sequential, galaxy maps (dark to light).
* ``ghost_icefire`` : diverging, signed SNR maps; light centre. Pair it with
  :func:`snr_norm` so zero sits at the centre.
"""
from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Optional

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, Normalize, TwoSlopeNorm

__all__ = [
    "ICE", "FIRE", "GOLD", "WALL", "GREEN", "NIGHT", "PALETTE",
    "COLORMAP_STOPS", "STYLE_FILE", "register_colormaps", "use", "snr_norm",
]

# ---------------------------------------------------------------------------
#  Palette
# ---------------------------------------------------------------------------
ICE = "#0072B2"    # 21 cm / HERA / neutral hydrogen
FIRE = "#D55E00"   # galaxies / Euclid
GOLD = "#E69F00"   # cross-power / the detection
WALL = "#6B7785"   # foregrounds, noise, wedge
GREEN = "#009E73"  # forecasts, model curves
NIGHT = "#1A1A1A"  # text and axes

PALETTE: Dict[str, str] = {
    "21cm": ICE,
    "hera": ICE,
    "galaxy": FIRE,
    "euclid": FIRE,
    "cross": GOLD,
    "detection": GOLD,
    "foreground": WALL,
    "noise": WALL,
    "wedge": WALL,
    "forecast": GREEN,
    "model": GREEN,
    "text": NIGHT,
    "axes": NIGHT,
}

# ---------------------------------------------------------------------------
#  Colormaps
# ---------------------------------------------------------------------------
COLORMAP_STOPS: Dict[str, List[str]] = {
    "ghost_winter": ["#F4F8FB", "#B7D3E8", "#4A8BB8", "#1D4E7A", "#0A1F3A"],
    "ghost_ember": ["#0B0B0F", "#5A0F14", "#B4281E", "#E8761A", "#F6D27A"],
    # Red stops darkened to match the blue side's L* (16.6, 45.2) so equal
    # |SNR| reads as equally strong on both sides. The original
    # #D9743A / #7A1010 were up to 14 L* lighter than their blue partners.
    "ghost_icefire": ["#0A2A4A", "#2E6FA6", "#E8EEF2", "#AD5016", "#610000"],
}

STYLE_FILE = Path(__file__).resolve().with_name("ghost.mplstyle")


def register_colormaps() -> None:
    """
    Register the ghost colormaps and their ``_r`` reverses with matplotlib.

    Names that are already registered are left alone, so repeated calls
    (and notebook re-runs) are harmless.
    """
    for name, stops in COLORMAP_STOPS.items():
        cmap = LinearSegmentedColormap.from_list(name, stops, N=256)
        for c in (cmap, cmap.reversed(name=f"{name}_r")):
            if c.name not in matplotlib.colormaps:
                matplotlib.colormaps.register(c, name=c.name)


def use() -> None:
    """Register the ghost colormaps, then apply ``ghost.mplstyle``."""
    register_colormaps()
    plt.style.use(str(STYLE_FILE))


def snr_norm(data=None, vmax: Optional[float] = None,
             symmetric: bool = True) -> Normalize:
    """
    Zero-centred normalisation for signed SNR maps drawn with ghost_icefire.

    Parameters
    ----------
    data : array_like, optional
        Values to be shown; used to set the limits when ``vmax`` is not given.
        Non-finite values are ignored.
    vmax : float, optional
        Explicit half-range: the norm spans ``[-vmax, vmax]``.
    symmetric : bool, optional
        If True (default), return ``Normalize(-m, m)`` with ``m = max|data|``,
        so equal colours mean equal |SNR| on both sides. If False and the
        data take both signs, return ``TwoSlopeNorm(0, min, max)``, which uses
        the full colour range on each side at the cost of that equality.

    Returns
    -------
    matplotlib.colors.Normalize
        A norm whose midpoint (0.5) maps to zero.
    """
    if vmax is not None:
        vmax = abs(float(vmax))
        if vmax == 0:
            raise ValueError("vmax must be non-zero")
        return Normalize(vmin=-vmax, vmax=vmax)
    if data is None:
        raise ValueError("give data or vmax")
    values = np.asarray(data, dtype=float)
    values = values[np.isfinite(values)]
    if values.size == 0:
        raise ValueError("data has no finite values")
    lo, hi = float(values.min()), float(values.max())
    if not symmetric and lo < 0 < hi:
        return TwoSlopeNorm(vcenter=0.0, vmin=lo, vmax=hi)
    m = max(abs(lo), abs(hi)) or 1.0
    return Normalize(vmin=-m, vmax=m)
