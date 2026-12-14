# Provenance: where every algorithm comes from

BoundCell 0.1.0 packages the code used for the paper. Nothing was re-implemented where a frozen
implementation existed; the frozen files were copied, and only their import paths were changed.

## Vendored frozen files (`src/boundcell/_frozen/`)

| Package file | Original file in the research repository | Original SHA256 | Change |
|---|---|---|---|
| `strict_boundary.py` | `boundcell/_strict_boundary.py` | `8411dde5fbd8a5c2854a05e2a01330bc40806fc0b9b392f61bc1ee56e245383d` | none (byte-identical) |
| `bounds.py` | `boundcell/bounds.py` | `63110f6eaa3fd80ca851a751942445221bf665120a7cee0b837e4463a8347f84` | `._strict_boundary` → `.strict_boundary` |
| `confidence.py` | `boundcell/confidence.py` | `7ba27d401275762144d2c28198e08a1056845372298641d4be5e5d9d8ab55ee9` | `._strict_boundary` → `.strict_boundary` |
| `paired_v1.py` | `scripts/paired_donor_inference_v1/inference.py` | `72dd8cc5703d329a2d588eed3fcfe60d20932701b6ac018455804d1bd6cdd3e1` | file-path loading of `_strict_boundary.py` replaced by a package import |
| `paired_v2.py` | `scripts/paired_donor_inference_v2/inference.py` | `84603d84d34ba2203ffbfb0343f2ef45d8d156ad3b54d29779649638d8f2e4b0` | `scripts.paired_donor_inference_v1.inference` → `.paired_v1` |
| `paired_v3.py` | `scripts/paired_donor_inference_v3/inference.py` | `342ed328f05752d42c2a3df77f357becfefc9dea7a77fcfd2b0a656694adb1f5` | `scripts.paired_donor_inference_v2.inference` → `.paired_v2` |

Full hashes are in `boundcell._frozen.PROVENANCE`; the hashes of the vendored files are checked by
`tests/test_frozen_integrity.py`.

- **Population claim** (`population_claim`): `paired_v3.infer` (paired donor inference v3 with
  erratum E1; α = 0.05, reference u = 1/5, stake c = 99/100, 31 quantile levels j/32, 48 exact
  bisection steps). The wrapper only validates inputs, calls `infer` once and reads the path; the stop
  is the first checked donor count whose binary64 lower bound, as an exact fraction, is ≥ the claim.
- **One donor** (`donor_bounds`): `confidence.responder_confidence_bounds` (step 2) on top of
  `bounds.responder_bounds` (step 1).
- **Measured donors** (`measured_donors_claim`): the construction of
  `scripts/run_kang_phase2d.py::_aggregate_confidence` — per donor `responder_confidence_bounds` and
  `harm_confidence_bounds` at α/n, averaged with `numpy.mean` over a Python list in donor order. The
  function itself is not copied (it is tied to that script's tables); the equivalence test calls the
  original function.

## Design functions

| Function | Source |
|---|---|
| `max_population_claim` | `fig4_r09.py::certain_limits` (`a ** (1 / n)`) |
| `min_donors_any_analysis`, `min_donors_two_group`, `earliest_stop` | `scripts/supp_table1_min_donors_v1.py` (exact rational arithmetic) |
| `perfect_data_ceiling` | frozen v3 on perfectly separated donors, as `scripts/fig4_cells_vs_donors_v1.py` and `scripts/design_box_v1/simulate.py` |
| `measured_donor_allowance`, `cells_for_allowance` | DKW radius of `confidence.dkw_epsilon` at α/(2N); `reports/boundcell_design_box_v1` section E |
| `simulate_measured_claim` | the simulation model of `reports/boundcell_design_box_v1` section D (not the same random stream; agreement is checked within Monte Carlo error) |

## Score

`score_gene_set` computes `log1p(counts * (10000 / total_counts))` and averages over the gene set, as
`boundcell/kang_phase2b.py::compute_logcp10k` and `module_mean`. (The Randolph scoring script wrote the
same quantity as `log1p(counts / total * 10000)`, which can differ in the last binary digit.) The
example data are the stored scores, not recomputed.

## Verification (run in the research repository; `validation/`, not shipped)

- **Equivalence**: 500 random inputs (empty conditions, single cells, ties, ties exactly at δ,
  identical arms, up to 2,979 cells per arm, up to 45 donors, scores up to 10^150); the original files
  and the installed package run in separate processes; every output is compared as exact strings
  (full canonical JSON of the population inference including exact rational statistics; `repr` of
  every float). Result: no difference.
- **Regression**: the paper's numbers recomputed with the installed package (Randolph and Soskic primary
  orders, whole paths bit for bit; Kang 63.3% and the 40,320 orders; Supp. Table 1; Box 1 columns 1, 2
  and 5; Fig. 4A for 330 orders × 6 cell levels; the 16,000 same-condition splits).

See `reports/boundcell_software_release_v1/test_report.md` in the research repository.
