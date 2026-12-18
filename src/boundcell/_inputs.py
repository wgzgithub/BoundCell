"""Input containers and checks shared by the public API.

The frozen algorithms validate their own inputs, but their messages are terse.
These checks run first so that a biologist sees which donor and which
condition is wrong, and what to do about it.
"""

from __future__ import annotations

import math
import warnings
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field

import numpy as np


class BoundCellWarning(UserWarning):
    """Warning about data that BoundCell can analyse but that deserves attention."""


@dataclass(frozen=True)
class Donor:
    """One independent unit (donor, patient, organoid line) of a paired design.

    Attributes
    ----------
    donor_id:
        A unique, non-empty label.
    control, treated:
        One score per cell for the donor's control and treated portions.
        An empty array means that no cell of this condition was captured.
    """

    donor_id: str
    control: np.ndarray = field(repr=False)
    treated: np.ndarray = field(repr=False)

    def __repr__(self) -> str:  # pragma: no cover - cosmetic
        return (f"Donor(donor_id={self.donor_id!r}, n_control={self.control.size}, "
                f"n_treated={self.treated.size})")

    def as_frozen_record(self) -> dict:
        """The mapping format expected by the population inference."""
        return {"donor_id": self.donor_id, "control_scores": self.control,
                "treated_scores": self.treated}


_CONTROL_KEYS = ("control", "control_scores")
_TREATED_KEYS = ("treated", "treated_scores")


def _scores(values, donor_id: str, arm: str) -> np.ndarray:
    if values is None:
        raise ValueError(f"Donor {donor_id!r}: the {arm} scores are missing. "
                         "Use an empty list if no cell of this condition was captured.")
    raw = np.asarray(values)
    if raw.ndim != 1:
        raise ValueError(f"Donor {donor_id!r}: {arm} scores must be a one-dimensional list "
                         f"of numbers (got an array of shape {raw.shape}).")
    if raw.size and raw.dtype.kind not in "iuf":
        raise ValueError(f"Donor {donor_id!r}: {arm} scores must be numbers "
                         f"(got values of type {raw.dtype}).")
    result = np.array(raw, dtype=np.float64, copy=True)
    bad = ~np.isfinite(result)
    if bad.any():
        raise ValueError(
            f"Donor {donor_id!r}: {int(bad.sum())} of {result.size} {arm} scores are not finite "
            "numbers (NaN or infinity). BoundCell never imputes scores; remove these cells "
            "before the analysis (for example with from_table(..., drop_nonfinite=True)) and "
            "report how many were removed.")
    return result


def _donor_id(value, position: int) -> str:
    if isinstance(value, bool) or value is None:
        raise ValueError(f"Donor at position {position + 1}: donor_id must be a non-empty label.")
    if isinstance(value, (int, np.integer)):
        value = str(value)
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"Donor at position {position + 1}: donor_id must be a non-empty label "
                         f"(got {value!r}).")
    return value


def _pick(record: Mapping, keys: tuple[str, str], donor_id: str, arm: str):
    present = [k for k in keys if k in record]
    if not present:
        raise ValueError(f"Donor {donor_id!r}: no {arm} scores. Give them under the key "
                         f"{keys[0]!r}; use an empty list if no cell was captured.")
    if len(present) == 2:
        raise ValueError(f"Donor {donor_id!r}: both {keys[0]!r} and {keys[1]!r} were given.")
    return record[present[0]]


def as_donors(donors) -> list[Donor]:
    """Convert the user's donor list into validated :class:`Donor` objects."""
    if isinstance(donors, Donor):
        donors = [donors]
    if isinstance(donors, (str, bytes)) or isinstance(donors, Mapping) or not isinstance(donors, Sequence):
        kind = type(donors).__name__
        hint = (" To analyse a table with one row per cell, first call "
                "boundcell.from_table(...).") if kind == "DataFrame" else ""
        raise TypeError(f"donors must be a list of donors in recruitment order (got {kind}).{hint}")
    if len(donors) == 0:
        raise ValueError("At least one donor is required.")
    result, seen = [], set()
    for position, record in enumerate(donors):
        if isinstance(record, Donor):
            donor_id, control, treated = record.donor_id, record.control, record.treated
            donor_id = _donor_id(donor_id, position)
        elif isinstance(record, Mapping):
            if "donor_id" not in record:
                raise ValueError(f"Donor at position {position + 1}: the key 'donor_id' is missing.")
            donor_id = _donor_id(record["donor_id"], position)
            control = _pick(record, _CONTROL_KEYS, donor_id, "control")
            treated = _pick(record, _TREATED_KEYS, donor_id, "treated")
        else:
            raise TypeError(f"Donor at position {position + 1} must be a boundcell.Donor or a "
                            f"mapping with donor_id, control and treated (got {type(record).__name__}).")
        if donor_id in seen:
            raise ValueError(f"Donor {donor_id!r} appears more than once. Each donor is one "
                             "independent unit and must be listed once, with all of its cells.")
        seen.add(donor_id)
        result.append(Donor(donor_id, _scores(control, donor_id, "control"),
                            _scores(treated, donor_id, "treated")))
    return result


def warn_empty_arms(donors: list[Donor]) -> list[str]:
    """Warn about donors with an empty condition (population claim)."""
    empty = [d.donor_id for d in donors if d.control.size == 0 or d.treated.size == 0]
    if empty:
        warnings.warn(
            f"{len(empty)} donor(s) have no cells in one condition: {', '.join(empty)}. "
            "Such a donor contributes a neutral contrast (Z = 0): it adds no evidence and "
            "slightly lowers the bound. Check that cells were not lost for a reason related "
            "to the treatment.",
            BoundCellWarning, stacklevel=3)
    return empty


def require_nonempty_arms(donors: list[Donor], what: str) -> None:
    """Claims about measured donors need cells in both conditions of every donor."""
    for d in donors:
        for arm, values in (("control", d.control), ("treated", d.treated)):
            if values.size == 0:
                raise ValueError(
                    f"Donor {d.donor_id!r} has no {arm} cells, so {what} cannot be computed "
                    "for it. Remove the donor explicitly and say so when reporting the result "
                    "(the claim then concerns the remaining donors only).")


def as_fraction_level(value, name: str, *, open_interval: bool = True) -> float:
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be a number between 0 and 1 (got {value!r}).") from exc
    if not math.isfinite(result) or not (0.0 < result < 1.0 if open_interval else 0.0 <= result <= 1.0):
        raise ValueError(f"{name} must lie strictly between 0 and 1 (got {value!r}). "
                         "Give fractions, for example 0.2 for 20%.")
    return result


def as_delta(value) -> float:
    """Minimum rise that counts as a response: a finite number >= 0 (score units)."""
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"delta must be a number >= 0 in score units (got {value!r}).") from exc
    if not math.isfinite(result) or result < 0:
        raise ValueError(f"delta must be a finite number >= 0 in score units (got {value!r}).")
    return result + 0.0


def describe_response(delta: float) -> str:
    """Words for the response definition used in summaries and sentences."""
    return "strict increase" if delta == 0 else f"increase by more than {delta:g}"


def warn_small_arms(donors: list[Donor], minimum: int = 5) -> None:
    small = [d.donor_id for d in donors if 0 < min(d.control.size, d.treated.size) < minimum]
    if small:
        warnings.warn(
            f"{len(small)} donor(s) have fewer than {minimum} cells in a condition "
            f"({', '.join(small[:10])}{', ...' if len(small) > 10 else ''}). The result is valid "
            "but such donors carry little evidence.", BoundCellWarning, stacklevel=3)
