import warnings

import pandas as pd

import boundcell as bc
from boundcell.cli import main


def test_kang_example_measured(examples):
    t = bc.read_table(examples / "kang2018_bcells_ifna.tsv.gz")
    donors = bc.from_table(t, control_label="control", treated_label="IFN-beta")
    m = bc.measured_donors_claim(donors)
    assert round(100 * m.lower, 1) == 63.3 and m.n_donors == 8


def test_randolph_example_population(examples):
    t = bc.read_table(examples / "randolph2021_cd4t_ifna.tsv.gz")
    order = pd.read_csv(examples / "randolph2021_primary_order.tsv", sep="\t").donor.tolist()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", bc.BoundCellWarning)
        donors = bc.from_table(t, control_label="mock", treated_label="influenza", order=order[:45])
    r = bc.population_claim(donors)
    assert r.stop_n == 8 and round(100 * r.reported_lower_bound, 1) == 23.4
    assert round(100 * r.final_lower_bound, 1) == 79.6


def test_cli_population_measured_design(examples, tmp_path, capsys):
    order = tmp_path / "order.txt"
    pd.read_csv(examples / "randolph2021_primary_order.tsv", sep="\t").donor.head(12).to_csv(order, index=False, header=False)
    out = tmp_path / "path.tsv"
    assert main(["population", "--input", str(examples / "randolph2021_cd4t_ifna.tsv.gz"), "--control", "mock",
                 "--treated", "influenza", "--order", str(order), "--output", str(out)]) == 0
    assert "SUPPORTED at donor 8" in capsys.readouterr().out
    assert len(pd.read_csv(out, sep="\t")) == 12
    assert main(["measured", "--input", str(examples / "kang2018_bcells_ifna.tsv.gz"), "--treated", "IFN-beta"]) == 0
    assert "at least 63.26%" in capsys.readouterr().out
    assert main(["design", "--donors", "3", "8"]) == 0
    text = capsys.readouterr().out
    # Upper limits are rounded up: 0.05 ** (1/3) = 0.3684 -> 36.9%.
    assert "36.9%" in text and "28.0%" in text
    assert "two-group" not in text


def test_cli_population_alpha_and_delta(examples, tmp_path, capsys):
    order = tmp_path / "order.txt"
    pd.read_csv(examples / "randolph2021_primary_order.tsv", sep="\t").donor.head(45).to_csv(
        order, index=False, header=False)
    base = ["population", "--input", str(examples / "randolph2021_cd4t_ifna.tsv.gz"),
            "--control", "mock", "--treated", "influenza", "--order", str(order)]
    assert main(base + ["--alpha", "0.025"]) == 0
    out = capsys.readouterr().out
    assert "one-sided alpha = 0.025" in out and "one-sided α = 0.025" in out
    assert main(base + ["--delta", "0.05"]) == 0
    assert "increase by more than 0.05" in capsys.readouterr().out
    assert main(base + ["--delta", "-1"]) == 2
    assert "delta must be" in capsys.readouterr().err


def test_cli_reports_bad_labels(examples, capsys):
    assert main(["measured", "--input", str(examples / "kang2018_bcells_ifna.tsv.gz"), "--treated", "stim"]) == 2
    assert "Found labels" in capsys.readouterr().err


def test_readme_sentences(examples):
    t = bc.read_table(examples / "kang2018_bcells_ifna.tsv.gz")
    donors = bc.from_table(t, donor="donor", condition="condition", score="score",
                           control_label="control", treated_label="IFN-beta")
    assert bc.measured_donors_claim(donors).report(cells="B cells", response="responded to IFN-β", donors="patients") == (
        "In these 8 patients, at least 63% of B cells responded to IFN-β (BoundCell claim about the measured donors, "
        "one-sided α = 0.05, strict increase; not a claim about other donors).")
    assert bc.population_claim(donors, claim=0.2).report(cells="B cells", response="responded to IFN-β") == (
        "At least 26% of B cells responded to IFN-β (BoundCell population claim, one-sided α = 0.05, "
        "strict increase, 8 paired donors, checked after every donor).")
