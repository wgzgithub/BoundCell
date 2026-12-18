"""Bounds for one donor: what share of this donor's cells responded?

Step 1 (frozen ``bounds.py``): the sharp bounds on the share of responding
cells that two separately measured distributions allow (Makarov bounds, with
the strict-increase convention for ties). They treat the measured cells as if
they were the whole distribution and therefore carry no sampling protection.

Step 2 (frozen ``confidence.py``): the same bounds after widening each
condition's distribution by a simultaneous DKW band, so that they hold with
probability at least 1 - alpha for the donor's cell distributions.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from ._frozen.confidence import FiniteSampleBounds, responder_confidence_bounds
from ._inputs import as_delta, as_fraction_level, describe_response


@dataclass(frozen=True)
class DonorBounds:
    """Result of :func:`donor_bounds`.

    ``protected_lower`` and ``protected_upper`` are the numbers to report.
    ``unprotected_lower`` and ``unprotected_upper`` describe the measured cells
    only and are shown to explain how much the sampling protection costs.
    """

    protected_lower: float
    protected_upper: float
    unprotected_lower: float
    unprotected_upper: float
    delta: float
    alpha: float
    epsilon_control: float
    epsilon_treated: float
    n_control: int
    n_treated: int
    reportable: str = "protected_lower, protected_upper"
    event: str = "treated score - control score > delta (strict)"
    raw: FiniteSampleBounds = field(repr=False, default=None)

    @property
    def sampling_allowance(self) -> float:
        """How much the protection lowered the minimum (unprotected - protected)."""
        return self.unprotected_lower - self.protected_lower

    def summary(self) -> str:
        return (f"Share of this donor's cells with a response ({describe_response(self.delta)}):\n"
                f"  reportable (with sampling protection, alpha = {self.alpha:g}): "
                f"[{self.protected_lower:.2%}, {self.protected_upper:.2%}]\n"
                f"  measured cells only (no protection, do not report as a guarantee): "
                f"[{self.unprotected_lower:.2%}, {self.unprotected_upper:.2%}]\n"
                f"  cells: {self.n_control} control, {self.n_treated} treated")

    def __str__(self) -> str:
        return self.summary()


def donor_bounds(control, treated, delta: float = 0.0, alpha: float = 0.05) -> DonorBounds:
    """Bounds on the share of one donor's cells whose score rose by more than ``delta``.

    Parameters
    ----------
    control, treated:
        One score per cell for the donor's control and treated portions
        (both non-empty, finite).
    delta:
        Minimum rise that counts as a response; ``0`` counts any strict increase.
    alpha:
        Error level of the sampling protection (split equally between the two
        conditions).

    Returns
    -------
    DonorBounds
        ``protected_*`` (reportable) and ``unprotected_*`` (measured cells only).
    """
    alpha = as_fraction_level(alpha, "alpha")
    delta = as_delta(delta)
    result = responder_confidence_bounds(control, treated, delta, alpha=alpha)
    return DonorBounds(
        protected_lower=result.confidence_lower, protected_upper=result.confidence_upper,
        unprotected_lower=result.plugin_lower, unprotected_upper=result.plugin_upper,
        delta=result.delta, alpha=result.alpha, epsilon_control=result.epsilon_control,
        epsilon_treated=result.epsilon_treated, n_control=result.n_control,
        n_treated=result.n_treated, raw=result)
