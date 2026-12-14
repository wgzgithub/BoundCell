"""Claims about the donor population: "at least q of cells respond".

The inference is the frozen paired-donor inference v3 with erratum E1
(``boundcell._frozen.paired_v3``), called unchanged. Its error level is fixed
at one-sided alpha = 0.05 and it supports only the strict increase of the
score (delta = 0). The guaranteed minimum it returns after each donor is a
valid lower confidence bound for every claim level q at once, and it stays
valid at whichever donor the experiment stops.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from fractions import Fraction

import pandas as pd

from ._frozen import paired_v3 as _v3
from ._frozen.paired_v2 import canonical_bytes as _canonical_bytes
from ._inputs import as_donors, as_fraction_level, warn_empty_arms, warn_small_arms

#: The population inference is frozen at this one-sided error level.
POPULATION_ALPHA = float(_v3.ALPHA)
#: The population inference supports only the strict increase (delta = 0).
POPULATION_DELTA = 0.0
#: Reference value u = 1/5 used by the frozen betting rule (it does not restrict q).
BET_REFERENCE_U = "1/5"


def _exact_claim(claim: float) -> Fraction:
    # Decimal claims such as 0.2 are read as the exact fraction 1/5, which is
    # the value the frozen code compares with. For a binary64 lower bound the
    # comparison gives the same answer as comparing with the float 0.2.
    return Fraction(str(claim)) if isinstance(claim, float) else Fraction(claim)


def batch_checks(first: int = 8, every: int = 1, n_max: int = 45) -> list[int]:
    """Donor counts at which a batched experiment checks the evidence.

    A first batch of ``first`` donors, then batches of ``every`` donors, and a
    final check at the budget ``n_max``. ``batch_checks(8, 5, 45)`` gives
    8, 13, ..., 43, 45, the schedule of Fig. 3B (k = 5).
    """
    for name, value in (("first", first), ("every", every), ("n_max", n_max)):
        if isinstance(value, bool) or int(value) != value or value < 1:
            raise ValueError(f"{name} must be a positive whole number (got {value!r}).")
    if first > n_max:
        raise ValueError("The first batch cannot be larger than the donor budget n_max.")
    checks = list(range(int(first), int(n_max) + 1, int(every)))
    if checks[-1] != n_max:
        checks.append(int(n_max))
    return checks


@dataclass(frozen=True)
class PopulationClaimResult:
    """Result of :func:`population_claim`.

    Attributes
    ----------
    claim:
        The pre-specified claim q ("at least q of cells respond").
    supported:
        Whether the guaranteed minimum reached ``claim`` at one of the checks.
    stop_n:
        The donor count at which it first did (``None`` if never).
    reported_n, reported_lower_bound:
        What to report: the donor count at the stop and its guaranteed
        minimum, or, if the claim was not supported, the last check and its
        guaranteed minimum ("not enough evidence").
    final_lower_bound:
        The guaranteed minimum after all donors given (for display).
    lower_bounds:
        The guaranteed minimum after donor 1, 2, ..., n (the path).
    checks:
        The donor counts at which the evidence was checked.
    raw:
        The unmodified output of the frozen inference, including exact
        rational statistics for every donor.
    """

    claim: float
    supported: bool
    stop_n: int | None
    reported_n: int
    reported_lower_bound: float
    final_lower_bound: float
    lower_bounds: tuple[float, ...]
    donor_ids: tuple[str, ...]
    checks: tuple[int, ...]
    empty_condition_donors: tuple[str, ...]
    alpha: float = POPULATION_ALPHA
    delta: float = POPULATION_DELTA
    target: str = "population of future donors (donors weighted equally)"
    raw: dict = field(repr=False, default_factory=dict)

    @property
    def n_donors(self) -> int:
        return len(self.donor_ids)

    def lower_bound_after(self, n: int) -> float:
        """Guaranteed minimum after the first ``n`` donors."""
        if not 1 <= n <= self.n_donors:
            raise ValueError(f"n must lie between 1 and {self.n_donors}.")
        return self.lower_bounds[n - 1]

    def donors_needed(self, claim: float) -> int | None:
        """First checked donor count at which another claim level was reached.

        Because all claim levels are read from one confidence sequence, several
        levels can be read off the same path without extra loss of the error
        guarantee (Fig. 2D).
        """
        q = _exact_claim(as_fraction_level(claim, "claim"))
        return next((n for n in self.checks if Fraction(self.lower_bounds[n - 1]) >= q), None)

    def to_frame(self) -> pd.DataFrame:
        """One row per donor count: donor added, guaranteed minimum, checks."""
        q = _exact_claim(self.claim)
        checks = set(self.checks)
        return pd.DataFrame({
            "n_donors": range(1, self.n_donors + 1),
            "donor_id": self.donor_ids,
            "lower_bound": self.lower_bounds,
            "checked": [n in checks for n in range(1, self.n_donors + 1)],
            "reaches_claim": [Fraction(lb) >= q for lb in self.lower_bounds],
            "is_stop": [n == self.stop_n for n in range(1, self.n_donors + 1)],
        })

    def canonical_bytes(self) -> bytes:
        """Stable serialisation of the frozen output (for hashing and audits)."""
        return _canonical_bytes(self.raw)

    def summary(self) -> str:
        lines = [
            "BoundCell population claim (paired donors, strict increase delta = 0, "
            f"one-sided alpha = {self.alpha:g})",
            f"  claim: at least {self.claim:.0%} of cells respond, about future donors",
            f"  donors given: {self.n_donors}; checks at: {_format_checks(self.checks)}",
        ]
        if self.supported:
            lines.append(f"  SUPPORTED at donor {self.stop_n}: guaranteed minimum "
                         f"{self.reported_lower_bound:.2%}")
        else:
            lines.append(f"  NOT ENOUGH EVIDENCE after {self.reported_n} donors: guaranteed "
                         f"minimum {self.reported_lower_bound:.2%} < {self.claim:.0%}")
        lines.append(f"  guaranteed minimum after all {self.n_donors} donors (display only): "
                     f"{self.final_lower_bound:.2%}")
        if self.empty_condition_donors:
            lines.append("  donors with an empty condition (counted as Z = 0, erratum E1): "
                         + ", ".join(self.empty_condition_donors))
        return "\n".join(lines)

    def __str__(self) -> str:
        return self.summary()

    def report(self, cells: str = "cells", response: str = "responded to the treatment",
               decimals: int = 0) -> str:
        """A sentence for the results section.

        The percentage is rounded *down* to ``decimals`` places, so the
        sentence never claims more than the guarantee.
        """
        from .reporting import floor_percent
        n = self.reported_n
        if self.supported:
            return (f"At least {floor_percent(self.reported_lower_bound, decimals)} of {cells} "
                    f"{response} (BoundCell population claim, one-sided α = {self.alpha:g}, "
                    f"strict increase, {n} paired donors, checked after "
                    f"{_describe_checks(self.checks)}).")
        return (f"The data did not support the claim that at least {self.claim:.0%} of {cells} "
                f"{response}: after {n} paired donors the guaranteed minimum was "
                f"{floor_percent(self.reported_lower_bound, decimals)} (BoundCell population claim, "
                f"one-sided α = {self.alpha:g}, strict increase; not enough evidence).")


def _format_checks(checks: Sequence[int]) -> str:
    if len(checks) > 1 and list(checks) == list(range(checks[0], checks[-1] + 1)):
        return f"every donor from {checks[0]} to {checks[-1]}"
    return ", ".join(map(str, checks))


def _describe_checks(checks: Sequence[int]) -> str:
    if len(checks) > 1 and list(checks) == list(range(checks[0], checks[-1] + 1)):
        return "every donor"
    return "donors " + ", ".join(map(str, checks))


def population_claim(donors, claim: float = 0.2,
                     checks: Iterable[int] | None = None) -> PopulationClaimResult:
    """Claim about the donor population: at least ``claim`` of cells respond.

    Parameters
    ----------
    donors:
        Donors in recruitment order, fixed before the scores are seen. Each is
        a :class:`boundcell.Donor` or a mapping with ``donor_id``,
        ``control`` and ``treated`` (one score per cell). Use
        :func:`boundcell.from_table` to build this list from a table.
    claim:
        The pre-specified claim q, as a fraction (0.2 means "at least 20%").
    checks:
        Donor counts at which the evidence is checked. ``None`` checks after
        every donor. For batches use :func:`batch_checks`, for example
        ``batch_checks(first=8, every=5, n_max=45)``.

    Returns
    -------
    PopulationClaimResult
        The guaranteed minimum after every donor, the stop and whether the
        claim was supported.

    Notes
    -----
    The error level is fixed at one-sided alpha = 0.05 and only the strict
    increase (delta = 0) is supported, as in the frozen implementation used
    for the paper. The first donor only initialises the evidence; with
    alpha = 0.05 a claim of 20% cannot be supported before the 8th donor
    (see :func:`boundcell.design.earliest_stop`).
    """
    q = as_fraction_level(claim, "claim")
    validated = as_donors(donors)
    empty = warn_empty_arms(validated)
    warn_small_arms(validated)
    n = len(validated)
    if checks is None:
        check_list = list(range(1, n + 1))
    else:
        check_list = sorted({int(c) for c in checks})
        if not check_list:
            raise ValueError("checks must contain at least one donor count.")
        bad = [c for c in check_list if not 1 <= c <= n]
        if bad:
            raise ValueError(f"checks must lie between 1 and the number of donors ({n}); "
                             f"got {bad}.")
    raw = _v3.infer([d.as_frozen_record() for d in validated])
    lower = tuple(row["lower_bound"] for row in raw["path"][1:])
    exact_q = _exact_claim(q)
    stop = next((c for c in check_list if Fraction(lower[c - 1]) >= exact_q), None)
    reported_n = stop if stop is not None else check_list[-1]
    return PopulationClaimResult(
        claim=q, supported=stop is not None, stop_n=stop, reported_n=reported_n,
        reported_lower_bound=lower[reported_n - 1], final_lower_bound=lower[-1],
        lower_bounds=lower, donor_ids=tuple(d.donor_id for d in validated),
        checks=tuple(check_list), empty_condition_donors=tuple(empty), raw=raw)
