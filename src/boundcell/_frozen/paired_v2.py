"""Paired v2 exact reference. Adapted from v1 SHA256
72dd8cc5703d329a2d588eed3fcfe60d20932701b6ac018455804d1bd6cdd3e1.
Parsing, anchor grid, CDF and strict convention are read-only v1 imports.
Evidence pairs are (Z,c). Legacy lambda fields explicitly refer to u=q only.
"""
from fractions import Fraction
from collections import Counter
import math
import json
from .paired_v1 import (  # packaging change: import path only
    _scores, _donor, _grid_from_anchor, _cdf, _fraction, _boundary,
    STRICT_BOUNDARY_REVISION, Q, ALPHA, GRID_SIZE, BISECTION_STEPS,
)
VERSION = "paired_donor_inference_v2"
ANALYSIS_CONTRACT_SHA256 = "92abab263592b06edcc0dc2d060e97a358ff6cf43dcf1b08409c4b3ef26f1f14"
C_MAX = Fraction(99,100)


def _validated_evidence(evidence):
    result = []
    for row in evidence:
        try:
            z, stake = row
        except (TypeError, ValueError) as exc:
            raise ValueError("Evidence rows must be (Z, c) pairs") from exc
        z, stake = _fraction(z, "Z"), _fraction(stake, "c")
        if not -1 <= z <= 1 or stake not in (0, C_MAX):
            raise ValueError("Require Z in [-1,1] and c in {0,99/100}")
        result.append((z, stake))
    return tuple(result)


def _capital(evidence, u):
    product = Fraction(1)
    for z, stake in evidence:
        product *= 1 - stake + stake * (1 + z) / (1 + u)
    return product


def capital(evidence, u):
    """Exact diagnostic K(u) for rational (Z, c) pairs; no tuning route."""
    u = _fraction(u, "u")
    if not 0 <= u <= 1:
        raise ValueError("u must lie in [0,1]")
    return _capital(_validated_evidence(evidence), u)


def _invert(evidence):
    # Exact rational arithmetic without repeated Fraction normalization.
    # For active c=99/100 and u=a/b, z=p/d, the factor is
    # ((a+b)*d + 99*(p+d)*b) / (100*(a+b)*d).
    # Grouping identical rational Z values is algebraically exact; zero c
    # factors are exactly one. Integer cross-products decide every branch.
    counts = Counter(z for z, stake in evidence if stake)
    def reaches(u):
        a, b = u.numerator, u.denominator
        numerator = denominator = 1
        for z, count in counts.items():
            p, d = z.numerator, z.denominator
            numerator *= ((a+b)*d + 99*(p+d)*b) ** count
            denominator *= (100*(a+b)*d) ** count
        return numerator >= 20 * denominator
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


def invert(evidence):
    """48 exact-branch bisections, then one downward binary64 step."""
    return _invert(_validated_evidence(evidence))


def _path_row(n, evidence):
    lower = _invert(evidence)
    # This is display-only. Exact products, not logs, decide inversion.
    log_q = math.fsum(math.log(float(1 - stake + stake * (1 + z) / (1 + Q))) for z, stake in evidence)
    return {
        "n_donors": n,
        "lower_bound": lower,
        "log_e_at_q": log_q,
        "reached_goal": Fraction(lower) >= Q,
    }


def infer(donors):
    """Return the endpoint and whole path for a recruitment-ordered donor list.

    The list length is the caller's locked endpoint, including the one anchor.
    Both arm fields are required; [] retains and charges missing capture.
    The public inference route has no adjustable alpha, q, grid or stake.
    All data remain in memory, and caller-owned arrays/mappings are untouched.
    """
    if not isinstance(donors, (list, tuple)) or not donors:
        raise ValueError("A nonempty recruitment-ordered donor list is required")
    seen, evidence, records = set(), [], []
    path = [_path_row(0, evidence)]
    history = None
    for index, raw in enumerate(donors):
        # Freeze this donor's action BEFORE looking at its record or scores.
        if index:
            cut_index = max(range(GRID_SIZE), key=lambda j: history[j])
            past_contrast = history[cut_index] / index
            stake = C_MAX if past_contrast > 0 else Fraction(0)
        donor_id, control, treated = _donor(raw, seen)
        if index == 0:
            grid = _grid_from_anchor(control, treated)
        c0, c1 = _cdf(control, grid, 0), _cdf(treated, grid, 1)
        differences = [x - y for x, y in zip(c0, c1)]
        common = {
            "donor_id": donor_id,
            "n_donors": index + 1,
            "n_control_cells": len(control),
            "n_treated_cells": len(treated),
            "empty_control": not len(control),
            "empty_treated": not len(treated),
        }
        if index == 0:
            history = differences.copy()
            common.update({
                "role": "initialization", "cut_index": None, "threshold": None,
                "c": 0.0, "c_exact": "0", "lambda_reference_u": "1/5",
                "lambda": 0.0, "lambda_exact": "0", "Z": None,
                "Z_exact": None, "X_control_exact": None,
                "X_treated_exact": None, "past_contrast_exact": None,
            })
        else:
            z = differences[cut_index]
            evidence.append((z, stake))
            common.update({
                "role": "evidence", "cut_index": cut_index,
                "threshold": float(grid[cut_index]), "c": float(stake),
                "c_exact": str(stake), "lambda_reference_u": "1/5",
                "lambda": float(stake / (1+Q)),
                "lambda_exact": str(stake / (1+Q)), "Z": float(z), "Z_exact": str(z),
                "X_control_exact": str(c0[cut_index]),
                "X_treated_exact": str(c1[cut_index]),
                "past_contrast_exact": str(past_contrast),
            })
            history = [old + new for old, new in zip(history, differences)]
        records.append(common)
        path.append(_path_row(index + 1, evidence))
    endpoint = path[-1]
    return {
        "version": VERSION,
        "analysis_contract_sha256": ANALYSIS_CONTRACT_SHA256,
        "strict_boundary_revision": STRICT_BOUNDARY_REVISION,
        "alpha": float(ALPHA), "q": float(Q), "delta": 0.0,
        "n_donors": len(donors), "initialization_donors": 1,
        "evidence_donors": len(donors) - 1,
        "active_bets": sum(stake > 0 for _, stake in evidence),
        "lower_bound": endpoint["lower_bound"],
        "log_e_at_q": endpoint["log_e_at_q"],
        "reached_goal": endpoint["reached_goal"],
        "grid": [float(t) for t in grid],
        "path": path, "donors": records,
    }


def canonical_bytes(result):
    """Stable serialization without timestamps or NaN, suitable for hashing."""
    return json.dumps(result, sort_keys=True, ensure_ascii=False,
                      separators=(",", ":"), allow_nan=False).encode("utf-8")
