import numpy as np
import pandas as pd
import pytest

import boundcell as bc


def table():
    return pd.DataFrame({"donor": ["a"] * 4 + ["b"] * 4, "condition": ["ctrl", "ctrl", "stim", "stim"] * 2,
                         "score": [0.1, 0.2, 0.9, 1.0, 0.3, 0.1, 0.5, 0.7]})


def test_from_table_and_back():
    donors = bc.from_table(table(), control_label="ctrl", treated_label="stim")
    assert [d.donor_id for d in donors] == ["a", "b"]
    assert donors[0].control.tolist() == [0.1, 0.2] and donors[1].treated.tolist() == [0.5, 0.7]
    back = bc.to_table(donors, control_label="ctrl", treated_label="stim")
    assert sorted(back.score) == sorted(table().score)


def test_order_and_label_errors():
    with pytest.raises(ValueError, match="Found labels"):
        bc.from_table(table(), control_label="control", treated_label="stim")
    with pytest.raises(ValueError, match="no cells"):
        bc.from_table(table(), control_label="ctrl", treated_label="stim", order=["a", "c"])
    with pytest.warns(bc.BoundCellWarning, match="left out"):
        d = bc.from_table(table(), control_label="ctrl", treated_label="stim", order=["b"])
    assert [x.donor_id for x in d] == ["b"]
    with pytest.raises(ValueError, match="not found"):
        bc.from_table(table(), score="ifn", control_label="ctrl", treated_label="stim")


def test_missing_condition_gives_empty_arm():
    t = table()
    t = t[~((t.donor == "b") & (t.condition == "stim"))]
    d = bc.from_table(t, control_label="ctrl", treated_label="stim")
    assert d[1].treated.size == 0


def test_nonfinite_scores():
    t = table()
    t.loc[0, "score"] = np.nan
    with pytest.raises(ValueError, match="never imputes"):
        bc.from_table(t, control_label="ctrl", treated_label="stim")
    with pytest.warns(bc.BoundCellWarning, match="Removed 1"):
        d = bc.from_table(t, control_label="ctrl", treated_label="stim", drop_nonfinite=True)
    assert d[0].control.tolist() == [0.2]


def test_other_labels_ignored_with_warning():
    t = pd.concat([table(), pd.DataFrame({"donor": ["a"], "condition": ["other"], "score": [5.0]})])
    with pytest.warns(bc.BoundCellWarning, match="ignored"):
        bc.from_table(t, control_label="ctrl", treated_label="stim")


def test_score_gene_set_and_from_anndata():
    anndata = pytest.importorskip("anndata")
    counts = np.array([[1, 0, 3, 6], [0, 2, 2, 6], [4, 4, 0, 2]], dtype=float)
    obs = pd.DataFrame({"donor": ["a", "a", "a"], "condition": ["c", "t", "t"], "ct": ["B", "B", "T"]},
                       index=["x", "y", "z"])
    ad = anndata.AnnData(counts, obs=obs, var=pd.DataFrame(index=["G1", "G2", "G3", "G4"]))
    expected = np.log1p(counts[:, [0, 2]] * (10000.0 / counts.sum(1)[:, None])).mean(1)
    assert np.array_equal(bc.score_gene_set(ad, ["G1", "G3"]), expected)
    with pytest.warns(bc.BoundCellWarning, match="not in the data"):
        bc.score_gene_set(ad, ["G1", "G3", "G2", "G4", "MISSING"])
    with pytest.raises(ValueError, match="Only 1 of 3"):
        bc.score_gene_set(ad, ["G1", "X", "Y"])
    donors = bc.from_anndata(ad, "donor", "condition", "c", "t", genes=["G1", "G3"], cell_type="ct", cell_types="B")
    assert donors[0].control.tolist() == [expected[0]] and donors[0].treated.tolist() == [expected[1]]
