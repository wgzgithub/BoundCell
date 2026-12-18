# API reference (version 0.2.0)

```python
import boundcell as bc
from boundcell import design
```

Throughout, a **donor** is an independent unit (donor, patient, organoid line) of a paired design,
with one score per cell for its control portion and one for its treated portion. A **response** is a
strict increase of the score (by more than δ). Fractions are given as numbers between 0 and 1.

- [Inputs](#inputs): `Donor`, `from_table`, `read_table`, `to_table`, `score_gene_set`, `from_anndata`
- [Population claim](#population-claim): `population_claim`, `batch_checks`, `PopulationClaimResult`
- [Claim about the measured donors](#claim-about-the-measured-donors): `measured_donors_claim`
- [One donor](#one-donor): `donor_bounds`
- [Design](#design): `boundcell.design`
- [Plotting](#plotting), [Reporting](#reporting), [Command line](#command-line), [Warnings and errors](#warnings-and-errors)

---

## Inputs

### `Donor(donor_id, control, treated)`

An immutable record: `donor_id` (non-empty string), `control` and `treated` (one-dimensional float
arrays; an empty array means no cell of that condition was captured). Every function also accepts
plain mappings `{"donor_id": ..., "control": [...], "treated": [...]}` (the keys
`control_scores`/`treated_scores` are accepted too).

### `from_table(df, donor="donor", condition="condition", score="score", control_label="control", treated_label="treated", order=None, drop_nonfinite=False)`

Builds the donor list from a table with one row per cell.

- **Input**: `df` (pandas DataFrame); column names; the two condition labels; `order`, a list of donor
  labels in recruitment order (default: order of first appearance); `drop_nonfinite` removes cells with
  missing scores (with a warning) instead of raising an error.
- **Output**: `list[Donor]` in recruitment order.
- **Checks**: missing columns, misspelt condition labels (the error lists the labels found), donors
  in `order` without cells, duplicated donors, non-numeric or missing scores. Rows with other
  condition labels are ignored with a warning; donors in the table but not in `order` are left out
  with a warning. A donor without cells of one condition gets an empty array.

```python
cells = bc.read_table("examples/data/kang2018_bcells_ifna.tsv.gz")
donors = bc.from_table(cells, control_label="control", treated_label="IFN-beta")
```

### `read_table(path)`

Reads a TSV (default), CSV (`.csv`, `.csv.gz`) or Parquet file. Numbers are parsed with round-trip
precision so that saved scores are read back exactly.

### `to_table(donors, donor="donor", condition="condition", score="score", control_label="control", treated_label="treated")`

The inverse of `from_table`: a DataFrame with one row per cell.

### `score_gene_set(adata, genes, layer=None, gene_symbols=None, total_counts=None, min_fraction_present=0.8)`

The paper's score: for every cell, the equal-weight mean over the gene set of
log(1 + counts × 10,000 / total counts).

- **Input**: an AnnData object with **raw counts** in `X` or `layer`; `genes` (list of names);
  `gene_symbols`, a column of `adata.var` if `var_names` are not symbols; `total_counts`, a column of
  `adata.obs` with each cell's total counts (default: row sums of the matrix).
- **Output**: a NumPy array with one score per cell.
- **Checks**: genes absent from the data are left out with a warning (never imputed); an error if fewer
  than `min_fraction_present` of the genes are found, if a name matches several features, or if the
  matrix has negative values; a warning if it has non-integer values.

```python
adata.obs["ifn"] = bc.score_gene_set(adata, hallmark_ifna_genes)
```

### `from_anndata(adata, donor, condition, control_label, treated_label, genes=None, score=None, cell_type=None, cell_types=None, order=None, layer=None, gene_symbols=None, total_counts=None, drop_nonfinite=False)`

Builds the donor list from AnnData. Give either `genes` (scored with `score_gene_set`) or `score` (an
existing `adata.obs` column). `cell_type` names the annotation column and `cell_types` the type(s) to
keep. Requires the optional dependency `anndata` (`pip install "boundcell[anndata]"`).

```python
donors = bc.from_anndata(adata, donor="donor_id", condition="stim", control_label="ctrl",
                         treated_label="stim", genes=hallmark_ifna_genes,
                         cell_type="cell_type", cell_types="B cells", order=recruitment_order)
```

---

## Population claim

### `population_claim(donors, claim=0.2, checks=None, *, alpha=0.05, delta=0.0)`

Claim about the donor population: "at least `claim` of cells respond", where a cell responds if its
score rose by more than `delta`. Paired-donor confidence sequence of the paper (Methods, "Guarantees
for the donor population").

- **Input**: `donors` in recruitment order (fixed before looking at the scores); `claim` (0 < claim < 1);
  `checks`, the donor counts at which the evidence is checked (default: after every donor);
  `alpha`, the one-sided error level (0 < α < 1); `delta` ≥ 0, the minimum rise in score units. The
  claim, α and δ must be fixed before the analysis. Divide α among several scores, cell types or
  directions (for example `alpha=0.025` for each of two scores); several claim levels for one score
  need no division.
- **Output**: `PopulationClaimResult` with
  - `supported` (bool), `stop_n` (first checked donor count at which the guaranteed minimum reached the
    claim, or `None`);
  - `reported_n`, `reported_lower_bound`: what to report — the stop and its guaranteed minimum, or the
    last check if the claim was not supported;
  - `lower_bounds`: guaranteed minimum after donor 1, 2, …, n; `final_lower_bound`: after all donors
    (display only);
  - `donor_ids`, `checks`, `empty_condition_donors`, `alpha`, `delta`;
  - `raw`: the full output of the inference (exact rational statistics per donor).
  - Methods: `lower_bound_after(n)`, `donors_needed(q)` (first checked donor count reaching another
    claim level), `to_frame()`, `summary()`, `report(cells=..., response=..., decimals=0)`,
    `canonical_bytes()`.
- **Notes**: the guaranteed minimum is valid for every claim level at once and at whichever donor the
  experiment stops. The first donor only initialises the evidence. A donor with no cells in one
  condition contributes a neutral contrast (Z = 0) and triggers a warning. At α = 0.05 and δ = 0 the
  output equals the implementation used for the paper exactly.

```python
cells = bc.read_table("examples/data/randolph2021_cd4t_ifna.tsv.gz")
order = pd.read_csv("examples/data/randolph2021_primary_order.tsv", sep="\t").donor.tolist()
donors = bc.from_table(cells, control_label="mock", treated_label="influenza", order=order[:45])
result = bc.population_claim(donors, claim=0.2)
result.stop_n, round(result.reported_lower_bound, 4)     # (8, 0.2344)
result.donors_needed(0.5)                               # 14
bc.population_claim(donors, claim=0.2, alpha=0.025).stop_n   # 10
```

### `batch_checks(first=8, every=1, n_max=45)`

Check schedule for batches: the first batch, then every `every` donors, and the budget `n_max`.
`batch_checks(8, 5, 45)` → `[8, 13, 18, 23, 28, 33, 38, 43, 45]`.

```python
bc.population_claim(donors, checks=bc.batch_checks(first=8, every=5, n_max=45)).stop_n   # 8
```

---

## Claim about the measured donors

### `measured_donors_claim(donors, alpha=0.05, delta=0.0)`

"In these n donors, at least … of cells responded." Each donor receives DKW-protected bounds at
α/n (split equally between its two conditions); the donors' bounds are averaged with equal weights.
The claim does not extend to other donors.

- **Input**: `donors` (every donor needs cells in both conditions; otherwise an error asks you to
  remove the donor explicitly); `alpha`; `delta` ≥ 0 (minimum rise that counts as a response). The
  bounds hold for all δ at once, so δ may be chosen after seeing the data.
- **Output**: `MeasuredDonorsResult` with `lower`, `upper` (protected, reportable), `plugin_lower`,
  `plugin_upper` (measured cells only), `decrease_lower`, `decrease_upper` (decrease by more than δ;
  if both directions are claimed, use α/2 for each),
  `n_donors`, `alpha`, `alpha_per_donor`, `delta`, `per_donor` (DataFrame: one row per donor with all
  bounds and the DKW radii), `summary()`, `report(cells=..., response=..., donors="donors", decimals=0)`.

```python
cells = bc.read_table("examples/data/kang2018_bcells_ifna.tsv.gz")
donors = bc.from_table(cells, control_label="control", treated_label="IFN-beta")
m = bc.measured_donors_claim(donors)
round(m.lower, 4), round(m.plugin_lower, 4)      # (0.6326, 0.9604)
```

---

## One donor

### `donor_bounds(control, treated, delta=0.0, alpha=0.05)`

Bounds on the share of one donor's cells whose score rose by more than `delta`.

- **Output**: `DonorBounds` with `protected_lower`, `protected_upper` (**reportable**: DKW protection
  at `alpha`, split equally between conditions), `unprotected_lower`, `unprotected_upper` (measured
  cells only; not a guarantee), `sampling_allowance`, `epsilon_control`, `epsilon_treated`,
  `n_control`, `n_treated`, `reportable` (names the reportable fields), `raw` (full result).

```python
r = bc.donor_bounds(range(1, 11), range(5, 15))   # Fig. 1A toy example
r.unprotected_lower                                # 0.4
```

---

## Design

All population limits are necessary conditions for paired designs, not sample-size recommendations.

| Function | Returns | Example |
|---|---|---|
| `max_population_claim(n_donors, alpha=0.05)` | α^(1/N): the most any analysis can claim about the population | `max_population_claim(8)` → 0.688 |
| `min_donors_any_analysis(claim, alpha=0.05)` | ⌈ln α / ln q⌉, computed exactly as the smallest n with qⁿ ≤ α | `min_donors_any_analysis(0.5)` → 5 |
| `earliest_stop(claim, alpha=0.05, cells_per_donor=200)` | earliest donor count at which BoundCell can support the claim (perfect data) | `earliest_stop(0.2)` → 8; `earliest_stop(0.5)` → 13; `earliest_stop(0.2, alpha=0.01)` → 11 |
| `perfect_data_ceiling(n_donors, cells_per_donor=100, alpha=0.05)` | most BoundCell can claim with N perfectly separated donors (runs the population inference); `cells_per_donor` may be a list of `(n_control, n_treated)` | `perfect_data_ceiling(8)` → 0.280 |
| `effect_size_ceiling(shift_sd)` | 2Φ(d/2) − 1: most unpaired data can ever guarantee when every cell rises by d SD | `effect_size_ceiling(1)` → 0.383 |
| `measured_donor_allowance(n_donors, cells, alpha=0.05)` | sampling allowance 2ε of a claim about N measured donors | `measured_donor_allowance(8, 324)` → 0.1997 |
| `cells_for_allowance(n_donors, allowance=0.2, alpha=0.05)` | cells per donor and condition for 2ε ≤ allowance | `cells_for_allowance(8)` → 324 |
| `simulate_measured_claim(n_donors, shift_sd=2, cells=200, n_sim=200, baseline_sd=0.3, alpha=0.05, seed=0)` | simulated guaranteed minima of a measured-donor claim (every cell rises by `shift_sd`) | median ≈ 0.45 for 8 donors |
| `design_table(donors=(3,4,6,8,10,20), alpha=0.05, cells_per_donor=100, measured_cells=200, measured_shift_sd=None, n_sim=200, seed=0)` | DataFrame, one row per N: `population_any_analysis_max`, `population_boundcell_max`, `measured_allowance`, optional `measured_minimum_simulated` | see Tutorial 3 |
| `min_donors_table(claims=(0.1,…,0.9), alpha=0.05, cells_per_donor=200)` | DataFrame like Supplementary Table 2: `any_analysis_paired`, `boundcell_earliest` | see Tutorial 3 |

Every design function takes the error level `alpha`; the values for α = 0.05 and 0.01 reproduce
Supplementary Table 2 of the paper.

---

## Plotting

### `plot_population_path(result, ax=None, claim=None, show_after_stop=True, color="#2a6fb0", label=None)`

Draws the guaranteed minimum against the number of donors, the claim line and the stop; the path after
the stop is drawn grey and dotted (display only). Returns the matplotlib axes. Needs `matplotlib`
(`pip install "boundcell[plot]"`).

## Reporting

`floor_percent(value, decimals=0)` formats a guaranteed minimum rounded **down**
(`floor_percent(0.21289, 1)` → `'21.2%'`). The `report()` methods of the results use it.

## Command line

```
boundcell population --input cells.tsv [--donor-col donor --condition-col condition --score-col score]
                     --control LABEL --treated LABEL [--order order.txt] [--claim 0.2]
                     [--alpha 0.05] [--delta 0]
                     [--checks 8 13 18 ... | --first 8 --every 5] [--output path.tsv] [--plot path.png]
                     [--cells "CD4 T cells" --response "responded to influenza" --decimals 0]
boundcell measured   --input cells.tsv ... [--alpha 0.05] [--delta 0] [--output per_donor.tsv]
boundcell design     [--donors 3 4 6 8 10 20] [--claims 0.1 0.2 ...] [--alpha 0.05]
                     [--cells 100] [--measured-cells 200] [--claim-cells 200] [--output design.tsv]
```

The order file lists one donor per line (or has a column named like `--donor-col`). Errors are printed
with exit status 2.

## Warnings and errors

`bc.BoundCellWarning` is issued for data that can be analysed but deserve attention: empty
conditions (population claim), donors with fewer than 5 cells in a condition, cells or donors left
out by `from_table`, genes missing from the data. Errors (`ValueError`, `TypeError`) are raised for
non-finite scores, duplicated donors, misspelt labels, claims or α outside (0, 1), negative or
non-finite δ, empty conditions in claims about measured donors, and checks outside the number of
donors.
