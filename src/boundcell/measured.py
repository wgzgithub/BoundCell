"""Claims about the measured donors only, e.g. "in these 8 patients, at least 63%".

Each donor receives the step-2 bounds of :func:`boundcell.donor_bounds` at
error level alpha / n (n donors), split equally between its two conditions,
and the donors' bounds are averaged with equal weights. This is the
construction of ``scripts/run_kang_phase2d.py::_aggregate_confidence`` used
for Fig. 4C. The result describes the measured donors, not future donors.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from ._frozen.confidence import harm_confidence_bounds, responder_confidence_bounds
from ._inputs import as_donors, as_fraction_level, require_nonempty_arms


@dataclass(frozen=True)
class MeasuredDonorsResult:
    """Result of :func:`measured_donors_claim`.

    ``lower`` and ``upper`` (with sampling protection) are the numbers to
    report; ``plugin_lower`` and ``plugin_upper`` describe the measured cells
    without protection. ``harm_*`` are the same bounds for a strict decrease
    by more than ``delta``.
    """

    lower: float
    upper: float
    plugin_lower: float
    plugin_upper: float
    harm_lower: float
    harm_upper: float
    plugin_harm_lower: float
    plugin_harm_upper: float
    n_donors: int
    alpha: float
    alpha_per_donor: float
    delta: float
    per_donor: pd.DataFrame = field(repr=False)
    target: str = "the measured donors only (donors weighted equally); not future donors"

    def summary(self) -> str:
        return (f"BoundCell claim about the {self.n_donors} measured donors (donors weighted "
                f"equally, alpha = {self.alpha:g}, alpha/{self.n_donors} per donor, "
                f"strict increase > {self.delta:g})\n"
                f"  guaranteed share of responding cells: at least {self.lower:.2%}, "
                f"at most {self.upper:.2%}\n"
                f"  without sampling protection (measured cells only): "
                f"[{self.plugin_lower:.2%}, {self.plugin_upper:.2%}]\n"
                "  this claim says nothing about donors that were not measured")

    def __str__(self) -> str:
        return self.summary()

    def report(self, cells: str = "cells", response: str = "responded to the treatment",
               donors: str = "donors", decimals: int = 0) -> str:
        """A sentence for the results section (percentage rounded down)."""
        from .reporting import floor_percent
        delta = "strict increase" if self.delta == 0 else f"increase by more than {self.delta:g}"
        return (f"In these {self.n_donors} {donors}, at least "
                f"{floor_percent(self.lower, decimals)} of {cells} {response} (BoundCell claim "
                f"about the measured donors, one-sided α = {self.alpha:g}, {delta}; "
                "not a claim about other donors).")


def measured_donors_claim(donors, alpha: float = 0.05, delta: float = 0.0) -> MeasuredDonorsResult:
    """Claim about the measured donors only.

    Parameters
    ----------
    donors:
        The measured donors (order does not matter except for floating-point
        summation order); every donor needs cells in both conditions.
    alpha:
        Familywise error level; each donor uses ``alpha / n``.
    delta:
        Minimum rise that counts as a response (``delta > 0`` is allowed here).

    Returns
    -------
    MeasuredDonorsResult
        Equal-weight averages over donors and a per-donor table.
    """
    alpha = as_fraction_level(alpha, "alpha")
    validated = as_donors(donors)
    require_nonempty_arms(validated, "a claim about the measured donors")
    alpha_per = alpha / len(validated)
    rows = []
    for d in validated:
        r = responder_confidence_bounds(d.control, d.treated, delta, alpha=alpha_per)
        h = harm_confidence_bounds(d.control, d.treated, delta, alpha=alpha_per)
        rows.append(dict(donor_id=d.donor_id, n_control=r.n_control, n_treated=r.n_treated,
                         lower=r.confidence_lower, upper=r.confidence_upper,
                         plugin_lower=r.plugin_lower, plugin_upper=r.plugin_upper,
                         harm_lower=h.confidence_lower, harm_upper=h.confidence_upper,
                         plugin_harm_lower=h.plugin_lower, plugin_harm_upper=h.plugin_upper,
                         epsilon_control=r.epsilon_control, epsilon_treated=r.epsilon_treated))
    per = pd.DataFrame(rows)
    # np.mean over a Python list in donor order, exactly as the frozen aggregate.
    mean = {k: float(np.mean([row[k] for row in rows])) for k in (
        "lower", "upper", "plugin_lower", "plugin_upper", "harm_lower", "harm_upper",
        "plugin_harm_lower", "plugin_harm_upper")}
    return MeasuredDonorsResult(**mean, n_donors=len(validated), alpha=alpha,
                                alpha_per_donor=alpha_per, delta=float(delta), per_donor=per)
