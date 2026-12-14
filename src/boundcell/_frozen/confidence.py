"""Finite-sample DKW outer confidence bounds for discrete Makarov bounds."""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np

from .bounds import responder_bounds
from .strict_boundary import strict_candidate_ranks  # packaging change: import path only


@dataclass(frozen=True)
class FiniteSampleBounds:
    plugin_lower: float
    plugin_upper: float
    confidence_lower: float
    confidence_upper: float
    delta: float
    alpha: float
    alpha_control: float
    alpha_treated: float
    epsilon_control: float
    epsilon_treated: float
    n_control: int
    n_treated: int
    event: str = "Y1 - Y0 > delta"
    method: str = "two-sided DKW outer confidence region"

    @property
    def plugin_width(self) -> float:
        return self.plugin_upper - self.plugin_lower

    @property
    def confidence_width(self) -> float:
        return self.confidence_upper - self.confidence_lower


def _finite_sample(values, name: str) -> np.ndarray:
    try:
        array = np.asarray(values, dtype=np.float64)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be a one-dimensional finite numeric array") from exc
    if array.ndim != 1 or array.size == 0:
        raise ValueError(f"{name} must be a non-empty one-dimensional array")
    if not np.all(np.isfinite(array)):
        raise ValueError(f"{name} must contain only finite values")
    return array.copy()


def _finite_scalar(value: float, name: str) -> float:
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


def dkw_epsilon(n: int, alpha: float) -> float:
    """Two-sided Massart DKW radius for a sample of size ``n``."""

    if isinstance(n, bool) or int(n) != n or n < 1:
        raise ValueError("n must be a positive integer")
    alpha = _finite_scalar(alpha, "alpha")
    if not 0.0 < alpha < 1.0:
        raise ValueError("alpha must lie strictly between 0 and 1")
    return float(np.sqrt(np.log(2.0 / alpha) / (2.0 * int(n))))


def _validate_alpha_split(alpha: float, alpha_split: tuple[float, float]) -> tuple[float, float, float]:
    alpha = _finite_scalar(alpha, "alpha")
    if not 0.0 < alpha < 1.0:
        raise ValueError("alpha must lie strictly between 0 and 1")
    if len(alpha_split) != 2:
        raise ValueError("alpha_split must contain two values")
    first = _finite_scalar(alpha_split[0], "alpha_split[0]")
    second = _finite_scalar(alpha_split[1], "alpha_split[1]")
    if first <= 0.0 or second <= 0.0 or abs(first + second - 1.0) > 1e-12:
        raise ValueError("alpha_split entries must be positive and sum to 1")
    return alpha, alpha * first, alpha * second


def _cdf_right(values: np.ndarray, points: np.ndarray) -> np.ndarray:
    return np.searchsorted(np.sort(values), points, side="right") / values.size


def _cdf_left(values: np.ndarray, points: np.ndarray) -> np.ndarray:
    return np.searchsorted(np.sort(values), points, side="left") / values.size


def responder_confidence_bounds(
    y0,
    y1,
    delta: float,
    *,
    alpha: float = 0.05,
    alpha_split: tuple[float, float] = (0.5, 0.5),
) -> FiniteSampleBounds:
    """Return a DKW outer confidence interval for ``P(Y1-Y0 > delta)``.

    The same empirical support grid and strict right/left CDF conventions as
    the validated plug-in Makarov implementation are used.  DKW bands are
    simultaneous over the whole real line, so this one result can be reused
    at multiple deltas for the same two empirical samples.
    """

    control = _finite_sample(y0, "y0")
    treated = _finite_sample(y1, "y1")
    delta = _finite_scalar(delta, "delta")
    alpha, alpha_control, alpha_treated = _validate_alpha_split(alpha, alpha_split)
    plugin = responder_bounds(control, treated, delta)
    epsilon_control = dkw_epsilon(control.size, alpha_control)
    epsilon_treated = dkw_epsilon(treated.size, alpha_treated)

    i0r, i0l, i1 = strict_candidate_ranks(np.sort(control), np.sort(treated), delta)
    control_right = i0r / control.size
    control_left = i0l / control.size
    treated_right = i1 / treated.size
    control_lower_right = np.clip(control_right - epsilon_control, 0.0, 1.0)
    control_upper_left = np.clip(control_left + epsilon_control, 0.0, 1.0)
    treated_lower_right = np.clip(treated_right - epsilon_treated, 0.0, 1.0)
    treated_upper_right = np.clip(treated_right + epsilon_treated, 0.0, 1.0)

    confidence_lower = max(0.0, float(np.max(control_lower_right - treated_upper_right)))
    confidence_upper = 1.0 - max(0.0, float(np.max(treated_lower_right - control_upper_left)))
    confidence_lower = float(np.clip(confidence_lower, 0.0, 1.0))
    confidence_upper = float(np.clip(confidence_upper, 0.0, 1.0))
    if confidence_lower > plugin.lower + 1e-12:
        raise RuntimeError("DKW confidence lower bound does not outer-cover plug-in lower bound")
    if plugin.upper > confidence_upper + 1e-12:
        raise RuntimeError("DKW confidence upper bound does not outer-cover plug-in upper bound")
    if confidence_lower > confidence_upper + 1e-12:
        raise RuntimeError("DKW confidence interval is internally inconsistent")
    return FiniteSampleBounds(
        plugin_lower=plugin.lower,
        plugin_upper=plugin.upper,
        confidence_lower=confidence_lower,
        confidence_upper=confidence_upper,
        delta=delta,
        alpha=alpha,
        alpha_control=alpha_control,
        alpha_treated=alpha_treated,
        epsilon_control=epsilon_control,
        epsilon_treated=epsilon_treated,
        n_control=control.size,
        n_treated=treated.size,
    )


def harm_confidence_bounds(
    y0,
    y1,
    delta: float,
    *,
    alpha: float = 0.05,
    alpha_split: tuple[float, float] = (0.5, 0.5),
) -> FiniteSampleBounds:
    """Return DKW bounds for ``P(Y1-Y0 < -delta)`` via margin exchange."""

    result = responder_confidence_bounds(
        y0=y1,
        y1=y0,
        delta=delta,
        alpha=alpha,
        alpha_split=alpha_split,
    )
    return replace(result, event="Y0 - Y1 > delta")


def responder_and_harm_confidence_bounds(
    y0,
    y1,
    delta: float,
    *,
    alpha: float = 0.05,
    alpha_split: tuple[float, float] = (0.5, 0.5),
) -> tuple[FiniteSampleBounds, FiniteSampleBounds]:
    """Compute responder and exchanged-margin harm confidence bounds."""

    return (
        responder_confidence_bounds(y0, y1, delta, alpha=alpha, alpha_split=alpha_split),
        harm_confidence_bounds(y0, y1, delta, alpha=alpha, alpha_split=alpha_split),
    )
