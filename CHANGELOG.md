# Changelog

## 0.1.0 (unreleased, prepared 2026-10-18)

First packaged release of the algorithms used in the BoundCell article.

- `population_claim`: claim about the donor population, checked after every
  donor or after batches (`batch_checks`). Frozen paired inference v3 with
  erratum E1, one-sided alpha = 0.05, strict increase (delta = 0).
- `measured_donors_claim`: claim about the measured donors only (alpha/n per
  donor, DKW protection, equal donor weights; delta >= 0).
- `donor_bounds`: bounds for one donor, with and without sampling protection.
- `boundcell.design`: donor limit alpha^(1/N), fewest donors for a claim,
  BoundCell's earliest stop, perfect-data ceiling, effect-size ceiling,
  sampling allowance, design and minimum-donor tables.
- `from_table`, `from_anndata`, `score_gene_set` (mean log1p(CP10K) over a
  gene set), `to_table`, `read_table`.
- `plot_population_path` (optional matplotlib).
- Command line: `boundcell population | measured | design`.
- The frozen algorithms are vendored unchanged except for import paths; an
  equivalence test against the original files (500 random inputs) is in
  `validation/`.

### Planned

- Two-group designs (each donor measured in only one condition; needs at
  least twice as many donors, Supp. Fig. 1). The analysis code exists in the
  research repository (`scripts/unpaired_donor_planner_b_v1/inference.py`)
  but has several routes and was not packaged in 0.1.0; it needs its own
  equivalence test before release.
- Upper bounds as the primary claim for safety questions ("at most 5% of
  cells are affected"); the measured-donor result already reports `harm_*`
  and `upper` bounds.
- An R wrapper (for now, R users export a per-cell table and use the command line).
