import warnings

import numpy as np
import pandas as pd
import pytest

import boundcell as bc
from conftest import perfect


def test_perfect_data_earliest_stop_20_and_50():
    r = bc.population_claim(perfect(20), claim=0.2)
    assert r.supported and r.stop_n == 8 and r.reported_n == 8
    assert r.donors_needed(0.5) == 13
    assert r.lower_bounds[6] < 0.2 <= r.lower_bounds[7]
    assert r.alpha == 0.05 and r.delta == 0.0


def test_path_is_prefix_consistent():
    rng = np.random.default_rng(1)
    donors = [dict(donor_id=str(i), control=rng.normal(0, 1, 50), treated=rng.normal(1, 1, 50)) for i in range(12)]
    full = bc.population_claim(donors)
    for n in (1, 5, 12):
        assert bc.population_claim(donors[:n]).final_lower_bound == full.lower_bound_after(n)


def test_no_effect_is_not_supported():
    rng = np.random.default_rng(2)
    donors = [dict(donor_id=str(i), control=rng.normal(0, 1, 100), treated=rng.normal(0, 1, 100)) for i in range(30)]
    r = bc.population_claim(donors)
    assert not r.supported and r.stop_n is None and r.reported_n == 30
    assert "did not support" in r.report()


def test_batch_checks():
    assert bc.batch_checks(8, 5, 45) == [8, 13, 18, 23, 28, 33, 38, 43, 45]
    assert bc.batch_checks(8, 10, 45) == [8, 18, 28, 38, 45]
    assert bc.batch_checks(8, 2, 45)[-2:] == [44, 45]
    with pytest.raises(ValueError):
        bc.batch_checks(50, 1, 45)


def test_checks_only_at_batches():
    r = bc.population_claim(perfect(20), checks=[10, 20])
    assert r.stop_n == 10 and r.checks == (10, 20)
    with pytest.raises(ValueError, match="between 1"):
        bc.population_claim(perfect(5), checks=[6])


def test_report_rounds_down():
    r = bc.population_claim(perfect(9))
    pct = 100 * r.reported_lower_bound
    sentence = r.report(cells="CD4 T cells", response="responded to influenza", decimals=1)
    assert sentence.startswith(f"At least {np.floor(pct * 10) / 10:.1f}% of CD4 T cells responded to influenza")
    assert "one-sided α = 0.05" in sentence and "8 paired donors" in sentence


def test_empty_condition_is_neutral_with_warning():
    donors = perfect(10)
    donors[3] = dict(donor_id="p3", control=[], treated=[1.0] * 100)
    with pytest.warns(bc.BoundCellWarning, match="neutral contrast"):
        r = bc.population_claim(donors)
    assert r.empty_condition_donors == ("p3",)
    assert r.raw["donors"][3]["empty_override"] is True


def test_input_errors():
    with pytest.raises(ValueError, match="more than once"):
        bc.population_claim([dict(donor_id="a", control=[1], treated=[2])] * 2)
    with pytest.raises(ValueError, match="not finite"):
        bc.population_claim([dict(donor_id="a", control=[1, np.nan], treated=[2])])
    with pytest.raises(TypeError, match="from_table"):
        bc.population_claim(pd.DataFrame({"x": [1]}))
    with pytest.raises(ValueError, match="strictly between"):
        bc.population_claim(perfect(3), claim=20)
    with pytest.raises(ValueError, match="'control'"):
        bc.population_claim([dict(donor_id="a", treated=[2])])
    with pytest.raises(ValueError, match="numbers"):
        bc.population_claim([dict(donor_id="a", control=["x"], treated=[2])])


def test_accepts_donor_objects_and_frozen_keys():
    d = [bc.Donor("a", np.zeros(10), np.ones(10)), dict(donor_id="b", control_scores=[0.0] * 10, treated_scores=[1.0] * 10)]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = bc.population_claim(d)
    assert r.donor_ids == ("a", "b")


def test_to_frame_and_canonical_bytes():
    r = bc.population_claim(perfect(10))
    f = r.to_frame()
    assert list(f.columns) == ["n_donors", "donor_id", "lower_bound", "checked", "reaches_claim", "is_stop"]
    assert f.is_stop.sum() == 1 and f.loc[f.is_stop, "n_donors"].item() == 8
    assert r.canonical_bytes() == bc.population_claim(perfect(10)).canonical_bytes()
