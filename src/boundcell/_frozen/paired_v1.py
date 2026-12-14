"""Frozen paired-donor inference; no data I/O, RNG, planning or parameter search.

CDFs, stakes and evidence comparisons are exact rationals. Only thresholds and
reported lower bounds use binary64. See the analysis contract and theory.
"""
from collections.abc import Mapping
from fractions import Fraction
import json
import math

import numpy as np

# Packaging change (import path only): the original loaded
# boundcell/_strict_boundary.py by file path; the vendored copy is imported
# directly. No helper with counters is called by infer(); at delta=0 right
# ranks are exactly np.searchsorted(side="right").
from . import strict_boundary as _boundary
STRICT_BOUNDARY_REVISION = _boundary.NUMERICAL_REVISION

ANALYSIS_CONTRACT_SHA256 = "7122bb26033db5ac66b77676483cc430d1f639272d4d1094c63ab4a7290db132"
VERSION = "paired_donor_inference_v1"
LAMBDA_MAX = Fraction(49, 100)
Q = Fraction(1, 5)
ALPHA = Fraction(1, 20)
GRID_SIZE = 33
BISECTION_STEPS = 48


def _scores(values, name):
    if values is None:
        raise ValueError(f"{name}: explicit array required; [] denotes empty capture")
    try:
        raw = np.asarray(values)
        if raw.ndim != 1 or raw.dtype.kind not in "iuf":
            raise ValueError("one-dimensional real numeric scores required")
        with np.errstate(over="raise", invalid="raise"):
            result = np.array(raw, dtype=np.float64, copy=True)
    except (TypeError, ValueError, OverflowError, FloatingPointError) as exc:
        raise ValueError(f"{name}: finite one-dimensional real numeric scores required") from exc
    if not np.isfinite(result).all():
        raise ValueError(f"{name}: nonfinite scores are forbidden")
    return result


def _donor(record, seen):
    if not isinstance(record, Mapping):
        raise ValueError("Each donor must be a mapping")
    required = ("donor_id", "control_scores", "treated_scores")
    if any(key not in record for key in required):
        raise ValueError("donor_id and both arm fields are required; use [] for empty capture")
    donor_id = record["donor_id"]
    if not isinstance(donor_id, str) or not donor_id.strip():
        raise ValueError("donor_id must be a nonempty string")
    if donor_id in seen:
        raise ValueError(f"Duplicate donor_id: {donor_id}")
    control = _scores(record["control_scores"], "control_scores")
    treated = _scores(record["treated_scores"], "treated_scores")
    seen.add(donor_id)
    return donor_id, control, treated


def _grid_from_anchor(control, treated):
    """B-style 33 pooled linear quantiles, with overflow-safe interpolation."""
    if not len(control) or not len(treated):
        return np.zeros(GRID_SIZE, dtype=float)
    ordered = np.sort(np.concatenate((control, treated)))
    grid = []
    for j in range(GRID_SIZE):
        h = Fraction((len(ordered) - 1) * j, GRID_SIZE - 1)
        left = h.numerator // h.denominator
        weight = h - left
        a = Fraction(float(ordered[left]))
        b = Fraction(float(ordered[min(left + 1, len(ordered) - 1)]))
        grid.append(float((1 - weight) * a + weight * b))
    return np.array(grid, dtype=float)


def _cdf(values, grid, arm):
    if not len(values):
        return [Fraction(arm)] * len(grid)
    # Delta=0: no arithmetic boundary shift; ties count on BOTH right CDFs.
    ranks = np.searchsorted(np.sort(values), grid, side="right")
    return [Fraction(int(rank), len(values)) for rank in ranks]


def _fraction(value, name):
    try:
        return Fraction(value)
    except (TypeError, ValueError, OverflowError, ZeroDivisionError) as exc:
        raise ValueError(f"{name} must be finite and rational-convertible") from exc


def _validated_evidence(evidence):
    result = []
    for row in evidence:
        try:
            z, stake = row
        except (TypeError, ValueError) as exc:
            raise ValueError("Evidence rows must be (Z, lambda) pairs") from exc
        z, stake = _fraction(z, "Z"), _fraction(stake, "lambda")
        if not -1 <= z <= 1 or not 0 <= stake <= LAMBDA_MAX:
            raise ValueError("Require Z in [-1,1] and lambda in [0,49/100]")
        result.append((z, stake))
    return tuple(result)


def _capital(evidence, u):
    product = Fraction(1)
    for z, stake in evidence:
        product *= 1 + stake * (z - u)
    return product


def capital(evidence, u):
    """Exact diagnostic K(u) for rational (Z, lambda) pairs; no tuning route."""
    u = _fraction(u, "u")
    if not 0 <= u <= 1:
        raise ValueError("u must lie in [0,1]")
    return _capital(_validated_evidence(evidence), u)


def _invert(evidence):
    if _capital(evidence, Fraction(0)) < 20:
        return 0.0
    low, high = 0.0, 1.0
    for _ in range(BISECTION_STEPS):
        mid = (low + high) / 2
        if _capital(evidence, Fraction(mid)) >= 20:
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
    log_q = math.fsum(math.log1p(float(stake * (z - Q))) for z, stake in evidence)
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
            stake = LAMBDA_MAX if past_contrast > 0 else Fraction(0)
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
                "lambda": 0.0, "lambda_exact": "0", "Z": None,
                "Z_exact": None, "X_control_exact": None,
                "X_treated_exact": None, "past_contrast_exact": None,
            })
        else:
            z = differences[cut_index]
            evidence.append((z, stake))
            common.update({
                "role": "evidence", "cut_index": cut_index,
                "threshold": float(grid[cut_index]), "lambda": float(stake),
                "lambda_exact": str(stake), "Z": float(z), "Z_exact": str(z),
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
