# Provenance: where every algorithm comes from

BoundCell packages the code used for the paper. Where an implementation existed, its files were
copied and only their import paths were changed. The original files are part of the paper's
analysis code (https://doi.org/10.5281/zenodo.25390762), at the paths given below.

## Copied files (`src/boundcell/_frozen/`)

| Package file | Original file in the analysis code | Original SHA256 | Change |
|---|---|---|---|
| `strict_boundary.py` | `boundcell/_strict_boundary.py` | `8411dde5fbd8a5c2854a05e2a01330bc40806fc0b9b392f61bc1ee56e245383d` | none (byte-identical) |
| `bounds.py` | `boundcell/bounds.py` | `63110f6eaa3fd80ca851a751942445221bf665120a7cee0b837e4463a8347f84` | `._strict_boundary` → `.strict_boundary` |
| `confidence.py` | `boundcell/confidence.py` | `7ba27d401275762144d2c28198e08a1056845372298641d4be5e5d9d8ab55ee9` | `._strict_boundary` → `.strict_boundary` |
| `paired_v1.py` | `scripts/paired_donor_inference_v1/inference.py` | `72dd8cc5703d329a2d588eed3fcfe60d20932701b6ac018455804d1bd6cdd3e1` | file-path loading of `_strict_boundary.py` replaced by a package import |
| `paired_v2.py` | `scripts/paired_donor_inference_v2/inference.py` | `84603d84d34ba2203ffbfb0343f2ef45d8d156ad3b54d29779649638d8f2e4b0` | `scripts.paired_donor_inference_v1.inference` → `.paired_v1` |
| `paired_v3.py` | `scripts/paired_donor_inference_v3/inference.py` | `342ed328f05752d42c2a3df77f357becfefc9dea7a77fcfd2b0a656694adb1f5` | `scripts.paired_donor_inference_v2.inference` → `.paired_v2` |

Full hashes are in `boundcell._frozen.PROVENANCE`; the hashes of the copied files are checked by
`tests/test_frozen_integrity.py`. `paired_v1.py` and `paired_v2.py` are kept because `paired_v3.py`
imports its parsing, constants and exact inversion from them.

## Functions

- **Population claim** (`population_claim`): `src/boundcell/_sequential.py`. It is `paired_v3.infer`
  with two settings made adjustable, as described in the Methods of the paper:
  - the claim is supported once the e-value reaches 1/α (the original compares with 20, α = 1/20);
  - with a minimum rise δ, a donor's contrast at a control threshold t counts the treated cells
    scoring at most t + δ, using the exact binary64 sum t + δ (the original is δ = 0).

  Everything else is the original rule: reference u = 1/5 for the stake, stake c ∈ {0, 99/100}, 31
  control-quantile levels j/32 chosen from the preceding donors only, the first donor as
  initialisation, a neutral contrast Z = 0 for a donor with an empty condition, exact rational
  e-values and 48 exact bisection steps followed by one downward binary64 step. The wrapper validates
  inputs, calls the inference once and reads the path; the stop is the first checked donor count
  whose binary64 lower bound, as an exact fraction, is ≥ the claim. At α = 0.05 and δ = 0 the output
  equals `paired_v3.infer` field by field (`tests/test_sequential.py`: 500 random inputs, the
  Randolph primary order and two further orders, and the Kang data).
- **One donor** (`donor_bounds`): `confidence.responder_confidence_bounds` (step 2) on top of
  `bounds.responder_bounds` (step 1).
- **Measured donors** (`measured_donors_claim`): per donor `responder_confidence_bounds` and, for
  decreases, `harm_confidence_bounds` at α/n, averaged with `numpy.mean` over a Python list in donor
  order, as in `scripts/run_kang_phase2d.py` (the analysis behind Fig. 4C).

## Design functions

| Function | Source |
|---|---|
| `max_population_claim` | α^(1/N) (limit 1 of Fig. 1B) |
| `min_donors_any_analysis`, `earliest_stop` | `scripts/supp_table1_min_donors_v1.py` (exact rational arithmetic; Supplementary Table 2) |
| `perfect_data_ceiling` | the population inference on perfectly separated donors (Fig. 4B, blue line; Fig. 4C) |
| `measured_donor_allowance`, `cells_for_allowance` | DKW radius of `confidence.dkw_epsilon` at α/(2N) |
| `effect_size_ceiling` | 2Φ(d/2) − 1 (limit 2 of Fig. 1B) |
| `simulate_measured_claim` | a planning simulation (normal scores, common shift); exploratory |

## Score

`score_gene_set` computes `log1p(counts * (10000 / total_counts))` and averages over the gene set, as
`boundcell/kang_phase2b.py` (`compute_logcp10k`, `module_mean`) in the analysis code. The example
data are the stored scores of the paper, not recomputed.

## Verification

- **Unit tests** (`tests/`, run on every install from source): integrity of the copied files; exact
  agreement of the population inference with the original at α = 0.05 and δ = 0; the effect of α and
  δ (hand calculations, exact sums at t + δ, invariance to rescaling score and δ together, earliest
  stops equal to `design.earliest_stop` for α = 0.1, 0.05, 0.025 and 0.01, and the error rate in a
  simulation where every cell rises by exactly δ); Supplementary Table 2; the example data.
- **Release check** (run against the analysis code before each release; its scripts are part of the
  analysis code): the original files and the installed package are run in separate processes on
  500 random inputs (empty conditions, single cells, ties, ties exactly at δ, identical arms, up to
  2,979 cells per arm, up to 45 donors, scores up to 10^150) and compared as exact strings; and the
  paper's numbers are recomputed with the installed package and compared with the stored results
  (Randolph and Soskic paths bit for bit; Kang 63.3% and the 40,320 orders; Supplementary Table 2;
  Fig. 4A for 330 orders × 6 cell levels; Fig. 4B; the 16,000 evaluations of Fig. 5C).
