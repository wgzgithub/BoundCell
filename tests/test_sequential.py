"""The population inference with adjustable alpha and delta.

At alpha = 0.05 and delta = 0 it must reproduce the paper's implementation
(``boundcell._frozen.paired_v3``) exactly; other settings are checked against
hand calculations, the design formulas and a small simulation.
"""
from fractions import Fraction

import numpy as np
import pandas as pd
import pytest

import boundcell as bc
from boundcell import _sequential as S
from boundcell import design
from boundcell._frozen import paired_v3 as V3
from boundcell._frozen.paired_v2 import canonical_bytes

FROZEN_ONLY = {"version", "erratum", "analysis_contract_sha256"}


def _same_as_frozen(donors):
    frozen = {k: v for k, v in V3.infer(donors).items() if k not in FROZEN_ONLY}
    new = {k: v for k, v in S.infer(donors).items() if k != "version"}
    return canonical_bytes(frozen) == canonical_bytes(new)


def _random_donors(rng):
    donors = []
    for i in range(int(rng.integers(1, 46))):
        kind = rng.random()
        m = 0 if kind < 0.04 else int(rng.integers(1, 3)) if kind < 0.1 else int(rng.integers(3, 400))
        kind = rng.random()
        n = 0 if kind < 0.04 else int(rng.integers(1, 3)) if kind < 0.1 else int(rng.integers(3, 400))
        style = rng.random()
        if style < 0.3:      # many ties
            control = rng.integers(0, 4, m).astype(float)
            treated = rng.integers(0, 6, n).astype(float)
        elif style < 0.4:    # identical arms
            control = rng.normal(0, 1, m)
            treated = control[:n].copy() if n <= m else rng.normal(0, 1, n)
        elif style < 0.5:    # very large scores
            control = rng.normal(0, 1, m) * 1e150
            treated = rng.normal(1, 1, n) * 1e150
        else:
            shift = rng.normal(0.8, 1.0)
            control = rng.normal(0, 1, m)
            treated = rng.normal(shift, rng.uniform(0.5, 2), n)
        donors.append(dict(donor_id=f"d{i}", control_scores=control, treated_scores=treated))
    return donors


def test_equals_frozen_implementation_on_random_inputs():
    rng = np.random.default_rng(20261218)
    for _ in range(500):
        assert _same_as_frozen(_random_donors(rng))


def test_equals_frozen_implementation_on_example_data(examples):
    t = bc.read_table(examples / "randolph2021_cd4t_ifna.tsv.gz")
    orders = bc.read_table(examples / "randolph2021_orders.tsv.gz")
    for k in (0, 1, 2):        # order 0 is the paper's primary order
        order = orders.loc[orders.order == k].sort_values("position").donor.tolist()
        donors = bc.from_table(t, control_label="mock", treated_label="influenza", order=order)
        assert _same_as_frozen([d.as_frozen_record() for d in donors])
    kang = bc.from_table(bc.read_table(examples / "kang2018_bcells_ifna.tsv.gz"),
                         control_label="control", treated_label="IFN-beta")
    assert _same_as_frozen([d.as_frozen_record() for d in kang])


def test_population_claim_defaults_reproduce_frozen_path(examples):
    t = bc.read_table(examples / "randolph2021_cd4t_ifna.tsv.gz")
    order = pd.read_csv(examples / "randolph2021_primary_order.tsv", sep="\t").donor.tolist()
    donors = bc.from_table(t, control_label="mock", treated_label="influenza", order=order)
    frozen = V3.infer([d.as_frozen_record() for d in donors])
    result = bc.population_claim(donors)
    assert result.lower_bounds == tuple(row["lower_bound"] for row in frozen["path"][1:])
    assert result.alpha == 0.05 and result.delta == 0.0


def test_contrast_with_delta_by_hand():
    # m = 4 control cells; level j = 16 uses the 3rd smallest control score t = 2.
    donor = dict(donor_id="a", control_scores=[0.0, 1.0, 2.0, 3.0],
                 treated_scores=[1.5, 2.5, 3.0, 4.5])
    level = lambda delta: S.infer([donor], delta=delta)["donors"][0]["levels"][15]
    assert level(0.0)["threshold"] == 2.0
    assert Fraction(level(0.0)["Z_exact"]) == Fraction(3, 5) - Fraction(1, 4)
    # delta = 1: treated cells at most 3 do not count; 3.0 rose by exactly 1 (a tie).
    assert Fraction(level(1.0)["Z_exact"]) == Fraction(3, 5) - Fraction(3, 4)


def test_delta_uses_the_exact_sum_of_threshold_and_delta():
    # 0.1 + 0.2 rounds to 0.30000000000000004 in binary64, but the exact sum is
    # smaller, so a treated cell at 0.30000000000000004 rose by more than 0.2.
    donor = dict(donor_id="a", control_scores=[0.1], treated_scores=[0.30000000000000004, 0.3])
    level = S.infer([donor], delta=0.2)["donors"][0]["levels"][0]
    assert level["threshold"] == 0.1 and level["X_treated_exact"] == "1/2"
    single = bc.donor_bounds([0.1], [0.30000000000000004, 0.3], delta=0.2)
    assert single.unprotected_lower == 0.5      # the same convention as donor_bounds


def test_delta_larger_than_any_rise_gives_zero():
    rng = np.random.default_rng(7)
    donors = [dict(donor_id=str(i), control=rng.normal(0, 1, 100), treated=rng.normal(3, 1, 100))
              for i in range(20)]
    assert bc.population_claim(donors).final_lower_bound > 0.5
    r = bc.population_claim(donors, delta=20.0)
    assert r.final_lower_bound == 0.0 and not r.supported
    assert "increase by more than 20" in r.report()


def test_delta_follows_the_scale_of_the_score():
    # Multiplying every score and delta by 4 (exact in binary64) changes nothing.
    rng = np.random.default_rng(8)
    donors = [dict(donor_id=str(i), control=rng.normal(0, 1, 150), treated=rng.normal(1.5, 1, 150))
              for i in range(25)]
    scaled = [dict(donor_id=d["donor_id"], control=4 * d["control"], treated=4 * d["treated"])
              for d in donors]
    a = bc.population_claim(donors, delta=0.3)
    b = bc.population_claim(scaled, delta=1.2)
    assert a.lower_bounds == b.lower_bounds


def test_smaller_alpha_never_gives_a_higher_bound():
    rng = np.random.default_rng(9)
    donors = [dict(donor_id=str(i), control=rng.normal(0, 1, 120), treated=rng.normal(2, 1, 120))
              for i in range(40)]
    bounds = {a: bc.population_claim(donors, alpha=a).lower_bounds for a in (0.1, 0.05, 0.025, 0.01)}
    for wide, narrow in ((0.1, 0.05), (0.05, 0.025), (0.025, 0.01)):
        assert all(n <= w for w, n in zip(bounds[wide], bounds[narrow]))
    assert bounds[0.01][-1] < bounds[0.1][-1]
    r = bc.population_claim(donors, alpha=0.025)
    assert r.alpha == 0.025 and r.raw["alpha"] == 0.025 and "α = 0.025" in r.report()


@pytest.mark.parametrize("alpha", [0.1, 0.05, 0.025, 0.01])
@pytest.mark.parametrize("claim", [0.2, 0.5])
def test_earliest_stop_on_perfect_data_matches_design(alpha, claim):
    donors = [dict(donor_id=f"p{i}", control=[0.0] * 200, treated=[1.0] * 200) for i in range(25)]
    r = bc.population_claim(donors, claim=claim, alpha=alpha)
    assert r.stop_n == design.earliest_stop(claim, alpha=alpha, cells_per_donor=200)


def test_error_rate_under_a_pure_shift_with_delta_equal_to_the_shift():
    # Every cell rises by exactly 1 SD (continuous scores). With delta = 1 the
    # share of cells that rose by more than delta is 0 under this pairing, so a
    # bound above 0 at any donor count is an error; it must occur in at most
    # alpha of the experiments (here alpha = 0.1, checked after every donor).
    rng = np.random.default_rng(10)
    errors, runs = 0, 300
    for _ in range(runs):
        donors = []
        for i in range(15):
            base = rng.normal(0, 0.3)
            donors.append(dict(donor_id=str(i), control=rng.normal(base, 1, 60),
                               treated=rng.normal(base + 1.0, 1, 60)))
        r = bc.population_claim(donors, delta=1.0, alpha=0.1)
        errors += max(r.lower_bounds) > 0
    assert errors / runs <= 0.1


def test_invalid_alpha_and_delta():
    donors = [dict(donor_id="a", control=[0.0], treated=[1.0])]
    for alpha in (0, 1, -0.1, 1.5, float("nan")):
        with pytest.raises(ValueError, match="alpha"):
            bc.population_claim(donors, alpha=alpha)
    for delta in (-0.1, float("inf"), float("nan"), "x"):
        with pytest.raises(ValueError, match="delta"):
            bc.population_claim(donors, delta=delta)
