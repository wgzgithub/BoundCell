# Changelog

## 0.2.0 (2026-12-18)

The error level and the response definition of the population claim can now be set, as described
in the paper.

- `population_claim(..., alpha=0.05, delta=0.0)` and `boundcell population --alpha --delta`: the
  one-sided error level (so that it can be divided among several scores, cell types or directions)
  and the minimum rise δ that counts as a response, both fixed before the analysis. With the
  defaults the results are identical to version 0.1.0 and to the paper.
- `design.perfect_data_ceiling(..., alpha=0.05)`; `design_table` now fills the BoundCell column for
  every α.
- `boundcell design` shows upper limits rounded up, as in the paper, and has `--claim-cells` for the
  earliest-stop column.
- Renamed: the decrease bounds of `measured_donors_claim` are now `decrease_lower`,
  `decrease_upper`, `plugin_decrease_lower` and `plugin_decrease_upper`.
- Removed: `design.min_donors_two_group` and the two-group column of `min_donors_table` and of
  `boundcell design` (the paper covers paired designs only); the constants `POPULATION_ALPHA` and
  `POPULATION_DELTA`.
- Documentation updated to the published article (figure and table numbers, α and δ).
- `read_table` no longer triggers a deprecation warning with pandas ≥ 3.1.

## 0.1.0 (2026-12-14)

First release of the algorithms used in the BoundCell article.

- `population_claim`: claim about the donor population, checked after every donor or after batches
  (`batch_checks`); one-sided α = 0.05, strict increase (δ = 0).
- `measured_donors_claim`: claim about the measured donors only (α/n per donor, DKW protection,
  equal donor weights; δ ≥ 0).
- `donor_bounds`: bounds for one donor, with and without sampling protection.
- `boundcell.design`: donor limit α^(1/N), fewest donors for a claim, BoundCell's earliest stop,
  perfect-data ceiling, effect-size ceiling, sampling allowance, design and minimum-donor tables.
- `from_table`, `from_anndata`, `score_gene_set` (mean log1p(CP10K) over a gene set), `to_table`,
  `read_table`.
- `plot_population_path` (optional matplotlib).
- Command line: `boundcell population | measured | design`.
