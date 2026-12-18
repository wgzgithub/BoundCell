"""Population inference: paired-donor confidence sequence with adjustable alpha and delta.

This is the population inference of the paper (``_frozen/paired_v3.py``) with
two settings made adjustable:

- ``alpha``: the claim is supported once the e-value reaches 1/alpha. The
  frozen code compares with 20, i.e. alpha = 1/20.
- ``delta``: a cell responds if its score rose by more than ``delta``. Each
  donor's contrast at a control threshold t counts the treated cells scoring
  at most t + delta ("adding delta to every control score"), with the exact
  binary64 sum t + delta (``strict_boundary.exact_searchsorted``), the same
  convention as the bounds for the measured donors. The frozen code is the
  case delta = 0.

Everything else is unchanged: 31 control-quantile levels j/32, the level and
the stake c in {0, 99/100} chosen from the preceding donors only, the first
donor as initialisation, a donor with an empty condition contributing Z = 0,
exact rational e-values and 48 exact bisection steps followed by one
downward binary64 step. At alpha = 1/20 and delta = 0 the output equals the
frozen implementation exactly (``tests/test_sequential_equivalence.py``).
"""

from __future__ import annotations

import math
from collections import Counter
from fractions import Fraction

import numpy as np

from ._frozen.paired_v1 import _donor
from ._frozen.paired_v2 import BISECTION_STEPS, C_MAX
from ._frozen.paired_v3 import LEVELS
from ._frozen.paired_v3 import Q as REFERENCE_U
from ._frozen.strict_boundary import NUMERICAL_REVISION, exact_searchsorted

VERSION = "boundcell.population"


def _statistics(control: np.ndarray, treated: np.ndarray, delta: float) -> list[dict]:
    """Contrast Z_j = k_j/(m+1) - #{treated <= t_j + delta}/n at every level j."""
    m, n = len(control), len(treated)
    if m == 0:
        return [dict(j=j, p_exact=str(p), k=None, threshold=None, X_control_exact=None,
                     X_treated_exact=None, Z_exact="0", empty_override=True)
                for j, p in enumerate(LEVELS, 1)]
    ordered = np.sort(control)
    ks = [min(m, max(1, (j * (m + 1) + 31) // 32)) for j in range(1, 32)]
    ts = [float(ordered[k - 1]) for k in ks]
    ranks = (exact_searchsorted(np.sort(treated), np.asarray(ts), delta, side="right")
             if n else None)
    records = []
    for j, (p, k, t) in enumerate(zip(LEVELS, ks, ts), 1):
        x0 = Fraction(k, m + 1)
        x1 = Fraction(int(ranks[j - 1]), n) if n else Fraction(1)
        z = x0 - x1 if n else Fraction(0)
        records.append(dict(j=j, p_exact=str(p), k=k, threshold=t, X_control_exact=str(x0),
                            X_treated_exact=str(x1), Z_exact=str(z), empty_override=(n == 0)))
    return records


def _invert(evidence, alpha: Fraction) -> float:
    """Largest u with K(u) >= 1/alpha (0 if none), decided in exact integer arithmetic."""
    counts = Counter(z for z, stake in evidence if stake)
    an, ad = alpha.numerator, alpha.denominator

    def reaches(u: Fraction) -> bool:
        # Factor for stake 99/100, u = a/b, z = p/d: ((a+b)d + 99(p+d)b) / (100(a+b)d).
        a, b = u.numerator, u.denominator
        numerator = denominator = 1
        for z, count in counts.items():
            p, d = z.numerator, z.denominator
            numerator *= ((a + b) * d + 99 * (p + d) * b) ** count
            denominator *= (100 * (a + b) * d) ** count
        return numerator * an >= denominator * ad          # K(u) >= 1/alpha

    if not reaches(Fraction(0)):
        return 0.0
    low, high = 0.0, 1.0
    for _ in range(BISECTION_STEPS):
        mid = (low + high) / 2
        if reaches(Fraction(mid)):
            low = mid
        else:
            high = mid
    return max(0.0, math.nextafter(low, -math.inf))


def _path_row(n: int, evidence, alpha: Fraction, q: Fraction) -> dict:
    lower = _invert(evidence, alpha)
    # Display only: exact products, not logarithms, decide the bound.
    log_q = math.fsum(math.log(float(1 - stake + stake * (1 + z) / (1 + q)))
                      for z, stake in evidence)
    return {"n_donors": n, "lower_bound": lower, "log_e_at_q": log_q,
            "reached_goal": Fraction(lower) >= q}


def infer(donors, *, alpha: Fraction = Fraction(1, 20), delta: float = 0.0,
          q: Fraction = REFERENCE_U) -> dict:
    """Guaranteed minimum after every donor of a recruitment-ordered donor list.

    ``donors`` are mappings with ``donor_id``, ``control_scores`` and
    ``treated_scores`` (``[]`` for an empty condition). ``alpha`` is an exact
    fraction in (0, 1), ``delta`` a finite number >= 0 and ``q`` the claim,
    used only for the display fields ``log_e_at_q`` and ``reached_goal``.
    """
    alpha, q = Fraction(alpha), Fraction(q)
    if not 0 < alpha < 1:
        raise ValueError("alpha must lie strictly between 0 and 1")
    if not 0 < q < 1:
        raise ValueError("q must lie strictly between 0 and 1")
    delta = float(delta) + 0.0                               # -0.0 -> 0.0
    if not math.isfinite(delta) or delta < 0:
        raise ValueError("delta must be a finite number >= 0")
    if not isinstance(donors, (list, tuple)) or not donors:
        raise ValueError("A nonempty recruitment-ordered donor list is required")
    seen, history, evidence, records = set(), None, [], []
    path = [_path_row(0, evidence, alpha, q)]
    for index, raw in enumerate(donors):
        # The level and stake for this donor are fixed before its scores are read.
        if index:
            selected = max(range(31), key=lambda j: history[j])
            past = history[selected] / index
            c = C_MAX if past > 0 else Fraction(0)
        else:
            selected, past, c = None, None, Fraction(0)
        donor_id, control, treated = _donor(raw, seen)
        levels = _statistics(control, treated, delta)
        zs = [Fraction(x["Z_exact"]) for x in levels]
        lam = c / (1 + REFERENCE_U)
        row = dict(donor_id=donor_id, n_donors=index + 1, n_control_cells=len(control),
                   n_treated_cells=len(treated), empty_control=(len(control) == 0),
                   empty_treated=(len(treated) == 0),
                   empty_override=(not len(control) or not len(treated)),
                   role="initialization" if index == 0 else "evidence",
                   c=float(c), c_exact=str(c), lambda_reference_u=str(REFERENCE_U),
                   **{"lambda": float(lam), "lambda_exact": str(lam)},
                   cut_index=selected, level_index=None if selected is None else selected + 1,
                   p=None if selected is None else float(LEVELS[selected]),
                   p_exact=None if selected is None else str(LEVELS[selected]),
                   k=None, threshold=None, Z=None, Z_exact=None, X_control_exact=None,
                   X_treated_exact=None, past_contrast_exact=None if past is None else str(past),
                   levels=levels)
        if index:
            v, z = levels[selected], zs[selected]
            evidence.append((z, c))
            row.update(k=v["k"], threshold=v["threshold"], Z=float(z), Z_exact=str(z),
                       X_control_exact=v["X_control_exact"], X_treated_exact=v["X_treated_exact"])
            history = [a + b for a, b in zip(history, zs)]
        else:
            history = zs.copy()
        records.append(row)
        path.append(_path_row(index + 1, evidence, alpha, q))
    final = path[-1]
    return dict(version=VERSION, strict_boundary_revision=NUMERICAL_REVISION,
                alpha=float(alpha), q=float(q), delta=delta, n_donors=len(donors),
                initialization_donors=1, evidence_donors=len(donors) - 1,
                active_bets=sum(c > 0 for _, c in evidence), lower_bound=final["lower_bound"],
                log_e_at_q=final["log_e_at_q"], reached_goal=final["reached_goal"],
                grid_kind="fixed_quantile_levels", grid=[float(p) for p in LEVELS],
                level_grid_exact=list(map(str, LEVELS)), path=path, donors=records)
