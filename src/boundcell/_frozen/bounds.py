"""Sharp discrete Makarov bounds for a strict responder event."""

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike
from .strict_boundary import strict_candidate_ranks  # packaging change: import path only


@dataclass(frozen=True)
class ResponderBounds:
    """Bounds for ``P(Y1 - Y0 > delta)`` under unknown coupling."""

    lower: float
    upper: float
    delta: float
    n_control: int
    n_treated: int
    event: str = "Y1 - Y0 > delta"


def _as_1d_float64(values: ArrayLike, name: str) -> np.ndarray:
    """Convert one sample to a validated, private one-dimensional array."""

    try:
        result = np.array(values, dtype=np.float64, copy=True)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be a one-dimensional finite numeric array") from exc
    if result.ndim != 1:
        raise ValueError(f"{name} must be one-dimensional")
    if result.size == 0:
        raise ValueError(f"{name} must not be empty")
    if not np.all(np.isfinite(result)):
        raise ValueError(f"{name} must contain only finite values")
    return result


def _as_finite_scalar(value: float, name: str) -> float:
    try:
        array = np.asarray(value)
        if array.ndim != 0:
            raise ValueError
        result = float(array)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be a finite scalar") from exc
    if not np.isfinite(result):
        raise ValueError(f"{name} must be finite")
    return result


def responder_bounds(
    y0: ArrayLike,
    y1: ArrayLike,
    delta: float,
) -> ResponderBounds:
    """Return sharp empirical bounds for the strict event ``Y1 - Y0 > delta``.

    The right- and left-continuous empirical CDF evaluations are kept
    explicit so that equality at ``delta`` is treated as a non-response.
    Only the support grid is used; no Cartesian product is constructed.
    """

    control = _as_1d_float64(y0, "y0")
    treated = _as_1d_float64(y1, "y1")
    threshold = _as_finite_scalar(delta, "delta")

    a = np.sort(control)
    b = np.sort(treated)
    i0r, i0l, i1 = strict_candidate_ranks(a, b, threshold)
    f1_right = i1 / b.size
    f0_right = i0r / a.size
    f0_left = i0l / a.size

    lower = max(0.0, float(np.max(f0_right - f1_right)))
    upper = 1.0 - max(0.0, float(np.max(f1_right - f0_left)))

    # These clips are only for floating point roundoff at the probability
    # boundaries; no statistical epsilon or nextafter adjustment is used.
    lower = float(np.clip(lower, 0.0, 1.0))
    upper = float(np.clip(upper, 0.0, 1.0))
    if lower > upper + 1e-12:
        raise RuntimeError(
            "discrete Makarov bounds are internally inconsistent: "
            f"lower={lower}, upper={upper}"
        )

    return ResponderBounds(
        lower=lower,
        upper=upper,
        delta=threshold,
        n_control=int(control.size),
        n_treated=int(treated.size),
    )


def makarov_pi(y0: ArrayLike, y1: ArrayLike, delta: float) -> tuple[float, float]:
    """Compatibility wrapper returning ``(lower, upper)``."""

    result = responder_bounds(y0, y1, delta)
    return result.lower, result.upper
