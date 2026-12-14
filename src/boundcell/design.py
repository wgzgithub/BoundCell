"""Design calculations: what can a study with N donors claim, and how many donors does a claim need?

Three layers (paired designs, claims "at least q of cells respond"):

1. :func:`max_population_claim` and :func:`min_donors_any_analysis`: the donor
   limit that no valid analysis can beat, even with perfect data
   (q^N <= alpha, the exact binomial bound when every donor responds).
2. :func:`earliest_stop` and :func:`perfect_data_ceiling`: the earliest donor
   count at which BoundCell itself can support a claim, and the most it can
   guarantee with N donors, both on perfectly separated data.
3. The number of donors a real study needs, which depends on the biology;
   it is found by checking after every donor (:func:`boundcell.population_claim`).

For claims about the measured donors only, :func:`measured_donor_allowance`
gives the sampling allowance that the DKW protection costs.

All population numbers are necessary conditions, not sample-size
recommendations.
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Sequence
from fractions import Fraction

import numpy as np
import pandas as pd

from ._frozen import paired_v3 as _v3
from ._frozen.confidence import dkw_epsilon, responder_confidence_bounds
from ._inputs import as_fraction_level

__all__ = [
    "max_population_claim", "min_donors_any_analysis", "min_donors_two_group",
    "earliest_stop", "perfect_data_ceiling", "effect_size_ceiling",
    "measured_donor_allowance", "cells_for_allowance", "simulate_measured_claim",
    "design_table", "min_donors_table",
]


def _positive_int(value, name: str) -> int:
    if isinstance(value, bool) or int(value) != value or value < 1:
        raise ValueError(f"{name} must be a positive whole number (got {value!r}).")
    return int(value)


def _exact(value, name: str) -> Fraction:
    value = as_fraction_level(value, name)
    return Fraction(str(value))


def max_population_claim(n_donors: int, alpha: float = 0.05) -> float:
    """Strongest population claim any analysis can support with ``n_donors`` donors: alpha^(1/N).

    Even with perfect data, a claim "at least q of cells respond" about the
    donor population needs q^N <= alpha. Examples (alpha = 0.05): 3 donors
    36.8%, 8 donors 68.8%, 20 donors 86.1%.
    """
    n = _positive_int(n_donors, "n_donors")
    a = as_fraction_level(alpha, "alpha")
    return a ** (1 / n)


def min_donors_any_analysis(claim: float, alpha: float = 0.05) -> int:
    """Fewest paired donors with which any analysis can support ``claim``: ceil(ln alpha / ln q).

    Computed exactly as the smallest n with q^n <= alpha. Examples
    (alpha = 0.05): 20% needs 2, 50% needs 5, 90% needs 29.
    """
    q, a = _exact(claim, "claim"), _exact(alpha, "alpha")
    n = 1
    while q ** n > a:
        n += 1
    return n


def min_donors_two_group(claim: float, alpha: float = 0.05) -> int:
    """Fewest donors in total (equal arms) for a two-group design: smallest even N with ((1+q)/2)^N <= alpha.

    A two-group design measures each donor in only one condition. This limit
    is a necessary condition; whether it can be attained is not known.
    """
    q, a = _exact(claim, "claim"), _exact(alpha, "alpha")
    n = 2
    while ((1 + q) / 2) ** n > a:
        n += 2
    return n


def _largest_contrast(cells_control: int) -> Fraction:
    # The frozen v3 statistic at its highest level j = 31 (statistics()).
    m = cells_control
    k = min(m, max(1, (31 * (m + 1) + 31) // 32))
    return Fraction(k, m + 1)


def earliest_stop(claim: float, alpha: float = 0.05, cells_per_donor: int = 200) -> int | None:
    """Earliest donor count at which BoundCell's population claim can be supported.

    The first donor only initialises the evidence; each further, perfectly
    separated donor multiplies it by at most f = 0.01 + 0.99 (1 + X)/(1 + q),
    where X = k/(m + 1) is the largest contrast one donor with m control cells
    can show. The claim is supported once the evidence reaches 1/alpha:
    1 + ceil(ln(1/alpha) / ln f) donors. Examples (alpha = 0.05, 200 cells):
    20% needs 8 donors, 50% needs 13.

    The population inference itself is fixed at alpha = 0.05; other alpha
    values are design calculations with the same evidence factor (as in
    Supp. Table 1). Returns ``None`` if the claim can never be supported.
    """
    q, a = _exact(claim, "claim"), _exact(alpha, "alpha")
    m = _positive_int(cells_per_donor, "cells_per_donor")
    f = Fraction(1, 100) + Fraction(99, 100) * (1 + _largest_contrast(m)) / (1 + q)
    if f <= 1:
        return None
    n = 2
    while f ** (n - 1) < 1 / a:
        n += 1
    return n


def perfect_data_ceiling(n_donors: int, cells_per_donor=100) -> float:
    """Most BoundCell's population claim can guarantee with ``n_donors`` perfectly separated donors.

    Runs the frozen population inference on ``n_donors`` donors whose treated
    cells all score above all of their control cells. ``cells_per_donor`` is
    either one number (cells per donor and condition) or a list of
    ``(n_control, n_treated)`` pairs, one per donor. Examples (100 cells):
    6 donors 7.7%, 8 donors 28.0%, 20 donors 68.0%.
    """
    n = _positive_int(n_donors, "n_donors")
    if isinstance(cells_per_donor, (int, np.integer)) and not isinstance(cells_per_donor, bool):
        m = _positive_int(cells_per_donor, "cells_per_donor")
        sizes = [(m, m)] * n
    else:
        sizes = [(_positive_int(c, "n_control"), _positive_int(t, "n_treated"))
                 for c, t in cells_per_donor]
        if len(sizes) != n:
            raise ValueError("Give one (n_control, n_treated) pair per donor.")
    donors = [dict(donor_id=f"p{i}", control_scores=[0.0] * c, treated_scores=[1.0] * t)
              for i, (c, t) in enumerate(sizes)]
    return _v3.infer(donors)["lower_bound"]


def effect_size_ceiling(shift_sd: float) -> float:
    """Most the data can ever guarantee when every cell rises by ``shift_sd`` SD: 2 Phi(d/2) - 1.

    For normally distributed scores with a common shift (limit 2 of Fig. 1B).
    Examples: 0.5 SD gives 20%, 1 SD 38%, 3 SD 87%.
    """
    from scipy.stats import norm
    d = float(shift_sd)
    if not math.isfinite(d):
        raise ValueError("shift_sd must be finite.")
    return max(0.0, 2 * float(norm.cdf(d / 2)) - 1)


def measured_donor_allowance(n_donors: int, cells: int, alpha: float = 0.05) -> float:
    """Sampling allowance 2 epsilon of a claim about ``n_donors`` measured donors.

    Each condition of each donor gets a DKW band at alpha / (2N), of radius
    epsilon = sqrt(ln(4N/alpha) / (2m)) for m cells; the guaranteed minimum
    can lose up to 2 epsilon relative to the measured cells. Keeping the
    allowance at or below 20 percentage points takes 275 cells per donor and
    condition for 3 donors, 324 for 8 and 348 for 13.
    """
    n = _positive_int(n_donors, "n_donors")
    m = _positive_int(cells, "cells")
    a = as_fraction_level(alpha, "alpha")
    return 2 * dkw_epsilon(m, a / (2 * n))


def cells_for_allowance(n_donors: int, allowance: float = 0.2, alpha: float = 0.05) -> int:
    """Fewest cells per donor and condition keeping the allowance 2 epsilon at or below ``allowance``.

    ceil(2 ln(4N/alpha) / allowance^2): 275, 324 and 348 cells for 3, 8 and 13
    donors at an allowance of 20 percentage points.
    """
    n = _positive_int(n_donors, "n_donors")
    tol = as_fraction_level(allowance, "allowance")
    a = as_fraction_level(alpha, "alpha")
    m = math.ceil(2 * math.log(4 * n / a) / tol ** 2)
    while measured_donor_allowance(n, m, a) > tol:  # guard against rounding
        m += 1
    return m


def simulate_measured_claim(n_donors: int, shift_sd: float = 2.0, cells: int = 200,
                            n_sim: int = 200, baseline_sd: float = 0.3, alpha: float = 0.05,
                            seed: int = 0) -> np.ndarray:
    """Simulated guaranteed minimum of a claim about the measured donors.

    Each simulated study has ``n_donors`` donors with baselines b ~ N(0, baseline_sd^2),
    control scores N(b, 1) and treated scores N(b + shift_sd, 1), ``cells`` per
    donor and condition (every cell responds, so the true share is 100%).
    Returns the guaranteed minimum of every study (the setting of Box 1, last
    column). Exploratory: a planning aid, not a guarantee.
    """
    n = _positive_int(n_donors, "n_donors")
    m = _positive_int(cells, "cells")
    reps = _positive_int(n_sim, "n_sim")
    a = as_fraction_level(alpha, "alpha")
    rng = np.random.default_rng(seed)
    out = np.empty(reps)
    for s in range(reps):
        lows = []
        for _ in range(n):
            b = rng.normal(0.0, baseline_sd)
            c = rng.normal(b, 1.0, m)
            t = rng.normal(b + shift_sd, 1.0, m)
            lows.append(responder_confidence_bounds(c, t, 0.0, alpha=a / n).confidence_lower)
        out[s] = np.mean(lows)
    return out


def design_table(donors: Sequence[int] = (3, 4, 6, 8, 10, 20), alpha: float = 0.05,
                 cells_per_donor: int = 100, measured_cells: int = 200,
                 measured_shift_sd: float | None = None, n_sim: int = 200,
                 seed: int = 0) -> pd.DataFrame:
    """A design look-up table like Box 1 of the paper.

    Columns, one row per donor count N:

    - ``population_any_analysis_max``: alpha^(1/N), the most any analysis can
      claim about the population (Box 1, first column);
    - ``population_boundcell_max``: the most BoundCell can claim about the
      population with perfectly separated data and ``cells_per_donor`` cells
      (Box 1, second column; only at alpha = 0.05, the frozen level);
    - ``measured_allowance``: the sampling allowance 2 epsilon of a claim about
      the N measured donors with ``measured_cells`` cells;
    - ``measured_minimum_simulated`` (only if ``measured_shift_sd`` is given):
      the median simulated guaranteed minimum for the measured donors when
      every cell rises by ``measured_shift_sd`` SD (Box 1, last column).

    The Box columns for real studies come from data and are not computed here.
    """
    a = as_fraction_level(alpha, "alpha")
    rows = []
    for n in donors:
        n = _positive_int(n, "donors")
        row = dict(n_donors=n, population_any_analysis_max=max_population_claim(n, a),
                   population_boundcell_max=(perfect_data_ceiling(n, cells_per_donor)
                                             if a == 0.05 else float("nan")),
                   measured_allowance=measured_donor_allowance(n, measured_cells, a))
        if measured_shift_sd is not None:
            sims = simulate_measured_claim(n, measured_shift_sd, measured_cells, n_sim,
                                           alpha=a, seed=seed)
            row["measured_minimum_simulated"] = float(np.median(sims))
        rows.append(row)
    return pd.DataFrame(rows)


def min_donors_table(claims: Iterable[float] = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9),
                     alpha: float = 0.05, cells_per_donor: int = 200) -> pd.DataFrame:
    """Fewest donors per claim, as in Supp. Table 1.

    Columns: ``any_analysis_paired`` (:func:`min_donors_any_analysis`),
    ``any_analysis_two_group_total`` (:func:`min_donors_two_group`) and
    ``boundcell_earliest`` (:func:`earliest_stop`).
    """
    return pd.DataFrame([dict(claim=float(q),
                              any_analysis_paired=min_donors_any_analysis(q, alpha),
                              any_analysis_two_group_total=min_donors_two_group(q, alpha),
                              boundcell_earliest=earliest_stop(q, alpha, cells_per_donor))
                         for q in claims])
