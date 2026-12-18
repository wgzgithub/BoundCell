import pytest

from boundcell import design as D


def test_donor_limit():
    assert [round(100 * D.max_population_claim(n), 1) for n in (3, 4, 6, 8, 10, 20)] == [36.8, 47.3, 60.7, 68.8, 74.1, 86.1]
    assert [D.min_donors_any_analysis(q) for q in (0.2, 0.5, 0.9)] == [2, 5, 29]
    assert D.min_donors_any_analysis(0.2, 0.01) == 3


def test_earliest_stop():
    assert [D.earliest_stop(q) for q in (0.1, 0.2, 0.3, 0.5, 0.7)] == [7, 8, 9, 13, 22]
    assert D.earliest_stop(0.9) == 85 and D.earliest_stop(0.9, cells_per_donor=5000) == 87
    assert D.earliest_stop(0.2, alpha=0.01) == 11


def test_min_donors_table_matches_supplementary_table_2():
    # Supplementary Table 2 of the paper, 200 cells per donor and condition.
    claims = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)
    t05 = D.min_donors_table(claims, alpha=0.05)
    t01 = D.min_donors_table(claims, alpha=0.01)
    assert t05.any_analysis_paired.tolist() == [2, 2, 3, 4, 5, 6, 9, 14, 29]
    assert t05.boundcell_earliest.tolist() == [7, 8, 9, 10, 13, 16, 22, 35, 85]
    assert t01.any_analysis_paired.tolist() == [2, 3, 4, 6, 7, 10, 13, 21, 44]
    assert t01.boundcell_earliest.tolist() == [9, 11, 13, 15, 19, 24, 33, 53, 130]
    assert list(t05.columns) == ["claim", "any_analysis_paired", "boundcell_earliest"]


def test_perfect_data_ceiling():
    assert [round(100 * D.perfect_data_ceiling(n), 1) for n in (5, 6, 8, 20)] == [0.0, 7.7, 28.0, 68.0]
    assert D.perfect_data_ceiling(2, [(10, 10), (20, 5)]) == 0.0
    # A smaller error level can only lower what perfect data can show.
    assert D.perfect_data_ceiling(20, alpha=0.01) < D.perfect_data_ceiling(20)
    with pytest.raises(ValueError):
        D.perfect_data_ceiling(3, [(10, 10)])


def test_effect_size_and_allowance():
    assert [round(100 * D.effect_size_ceiling(d)) for d in (0.5, 1, 1.35, 3)] == [20, 38, 50, 87]
    assert [D.cells_for_allowance(n) for n in (3, 8, 13)] == [275, 324, 348]
    assert D.measured_donor_allowance(8, 324) <= 0.2 < D.measured_donor_allowance(8, 323)


def test_tables():
    t = D.design_table((3, 8), measured_shift_sd=2.0, n_sim=20)
    assert list(t.columns) == ["n_donors", "population_any_analysis_max", "population_boundcell_max",
                               "measured_allowance", "measured_minimum_simulated"]
    m = D.min_donors_table((0.2, 0.5))
    assert m.boundcell_earliest.tolist() == [8, 13]


def test_api_doc_examples():
    assert round(D.max_population_claim(8), 3) == 0.688
    assert D.min_donors_any_analysis(0.5) == 5
    assert D.earliest_stop(0.2) == 8 and D.earliest_stop(0.5) == 13
    assert round(D.perfect_data_ceiling(8), 3) == 0.280
    assert round(D.effect_size_ceiling(1), 3) == 0.383
    assert round(D.measured_donor_allowance(8, 324), 4) == 0.1997 and D.cells_for_allowance(8) == 324
