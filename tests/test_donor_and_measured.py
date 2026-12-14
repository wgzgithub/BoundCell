import numpy as np
import pytest

import boundcell as bc


def test_fig1_toy_example():
    # Fig. 1A: control 1..10, treated 5..14: the data guarantee at least 40%.
    r = bc.donor_bounds(np.arange(1, 11), np.arange(5, 15))
    assert r.unprotected_lower == pytest.approx(0.4) and r.unprotected_upper == 1.0
    assert r.protected_lower <= r.unprotected_lower
    assert r.reportable.startswith("protected")


def test_ties_are_not_responses():
    r = bc.donor_bounds([0, 0, 0, 0], [0, 0, 0, 0])
    assert r.unprotected_lower == 0.0 and r.unprotected_upper == 0.0
    r = bc.donor_bounds([0, 1], [1, 2], delta=1.0)  # rises of exactly 1 do not count
    assert r.unprotected_upper == 0.5


def test_protection_shrinks_with_cells():
    rng = np.random.default_rng(3)
    small = bc.donor_bounds(rng.normal(0, 1, 50), rng.normal(3, 1, 50))
    large = bc.donor_bounds(rng.normal(0, 1, 5000), rng.normal(3, 1, 5000))
    assert small.sampling_allowance > large.sampling_allowance


def test_donor_errors():
    with pytest.raises(ValueError):
        bc.donor_bounds([], [1.0])
    with pytest.raises(ValueError):
        bc.donor_bounds([1.0, np.inf], [1.0])


def test_measured_is_mean_of_alpha_over_n_bounds():
    rng = np.random.default_rng(4)
    donors = [dict(donor_id=str(i), control=rng.normal(0, 1, 80), treated=rng.normal(2, 1, 80)) for i in range(5)]
    m = bc.measured_donors_claim(donors, alpha=0.05)
    per = [bc.donor_bounds(d["control"], d["treated"], alpha=0.01).protected_lower for d in donors]
    assert m.alpha_per_donor == 0.01
    assert m.lower == float(np.mean(per))
    assert list(m.per_donor.donor_id) == [str(i) for i in range(5)]
    assert m.lower <= m.plugin_lower <= m.plugin_upper <= m.upper


def test_measured_delta_positive_allowed():
    rng = np.random.default_rng(5)
    donors = [dict(donor_id=str(i), control=rng.normal(0, 1, 200), treated=rng.normal(2, 1, 200)) for i in range(3)]
    a = bc.measured_donors_claim(donors, delta=0.0)
    b = bc.measured_donors_claim(donors, delta=1.0)
    assert b.lower <= a.lower and b.delta == 1.0
    assert "In these 3 patients" in a.report(donors="patients")


def test_measured_empty_condition_is_an_error():
    with pytest.raises(ValueError, match="Remove the donor explicitly"):
        bc.measured_donors_claim([dict(donor_id="a", control=[], treated=[1.0])])


def test_floor_percent():
    assert bc.floor_percent(0.21289, 1) == "21.2%"
    assert bc.floor_percent(0.6326) == "63%"
    assert bc.floor_percent(0.63) == "63%"
