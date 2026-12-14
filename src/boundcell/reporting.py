"""Helpers for writing BoundCell results into a paper."""

from __future__ import annotations

import math


def floor_percent(value: float, decimals: int = 0) -> str:
    """Format a guaranteed minimum as a percentage, rounded down.

    Rounding a lower bound up would claim slightly more than the guarantee,
    so sentences produced by BoundCell always round down:
    ``floor_percent(0.21289, 1) == '21.2%'``.
    """
    if isinstance(decimals, bool) or int(decimals) != decimals or decimals < 0:
        raise ValueError("decimals must be a non-negative whole number.")
    scale = 10 ** int(decimals)
    # A tiny tolerance keeps values such as 0.63 (stored as 0.6299999...) at 63%.
    floored = math.floor(value * 100 * scale + 1e-9) / scale
    return f"{floored:.{int(decimals)}f}%"


def ceil_percent(value: float, decimals: int = 0) -> str:
    """Format a guaranteed maximum as a percentage, rounded up."""
    if isinstance(decimals, bool) or int(decimals) != decimals or decimals < 0:
        raise ValueError("decimals must be a non-negative whole number.")
    scale = 10 ** int(decimals)
    ceiled = math.ceil(value * 100 * scale - 1e-9) / scale
    return f"{ceiled:.{int(decimals)}f}%"
