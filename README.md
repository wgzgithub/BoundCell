# BoundCell

**What share of cells responded to a treatment — guaranteed — and how many donors does that claim need?**

Single-cell sequencing destroys the cells it measures, so control and treated cells are different
cells: we never see how one cell changed. BoundCell reports the share of responding cells that the
data *guarantee* over every way the cells could be paired, with donors as the independent units and
a finite-sample error guarantee. It also tells you, before the experiment, what a design with N
donors can claim.

> Version 0.1.0 is available from this repository under the [BSD 3-Clause License](LICENSE).
> The package is not yet on PyPI.

## Install

Python ≥ 3.10. Required: numpy, pandas, scipy.

```bash
git clone https://github.com/wgzgithub/BoundCell.git
cd BoundCell
pip install .
# optional extras: AnnData input, plotting, development tools
pip install ".[anndata,plot]"
```

## Five-minute start: from a table to a claim

BoundCell needs one table with **one row per cell**: the donor, the condition and a score fixed in
advance (for example, the mean of log(1 + counts per 10,000) over a published gene set).

```
donor   condition   score
1       control     0.2628
1       control     0.2727
1       IFN-beta    0.9412
...
```

The example files in `examples/data/` are such tables. In Python:

```python
import boundcell as bc

cells = bc.read_table("examples/data/kang2018_bcells_ifna.tsv.gz")
donors = bc.from_table(cells, donor="donor", condition="condition", score="score",
                       control_label="control", treated_label="IFN-beta")

# Claim about these 8 patients only
print(bc.measured_donors_claim(donors).report(cells="B cells", response="responded to IFN-β",
                                              donors="patients"))
# In these 8 patients, at least 63% of B cells responded to IFN-β (BoundCell claim about the
# measured donors, one-sided α = 0.05, strict increase; not a claim about other donors).

# Claim about the patient population (donors in recruitment order)
result = bc.population_claim(donors, claim=0.2)
print(result.report(cells="B cells", response="responded to IFN-β"))
# At least 26% of B cells responded to IFN-β (BoundCell population claim, one-sided α = 0.05,
# strict increase, 8 paired donors, checked after every donor).
```

The same from the command line:

```bash
boundcell measured --input examples/data/kang2018_bcells_ifna.tsv.gz --treated IFN-beta
boundcell population --input examples/data/randolph2021_cd4t_ifna.tsv.gz \
    --control mock --treated influenza --order examples/data/randolph2021_primary_order.tsv \
    --claim 0.2 --output path.tsv --plot path.png
boundcell design --donors 3 4 6 8 10 20
```

`boundcell population` on the Randolph example prints, among other lines,
`SUPPORTED at donor 8: guaranteed minimum 23.44%`.

### From R

Export one row per cell and call the command line:

```r
# Seurat object `obj` with a pre-computed score in obj$ifn_score
cells <- data.frame(donor = obj$donor_id, condition = obj$condition, score = obj$ifn_score)
write.table(cells, "scores.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
# Recruitment order: one donor per line, fixed before looking at the scores
writeLines(as.character(recruitment_order), "order.txt")
system("boundcell population --input scores.tsv --control unstim --treated stim --order order.txt --output path.tsv")
```

Write scores with full precision (R's `write.table` keeps 15 significant digits by default; use
`format(x, digits = 17)` if you need the exact values of a previous Python analysis).

## Two kinds of claim

| | Claim about the **measured donors** | Claim about the **donor population** |
|---|---|---|
| Function | `measured_donors_claim` | `population_claim` |
| Example sentence | "In these 8 patients, at least 63% of B cells responded." | "At least 23% of CD4 T cells respond to influenza." |
| What limits it | cells per donor | the number of donors |
| Donors needed | any number, even 1 | ≥ 8 for "at least 20%", ≥ 13 for "at least 50%" (BoundCell) |
| Error level | any α (default 0.05) | fixed: one-sided α = 0.05 |
| Response definition | increase by more than δ (δ ≥ 0) | any increase (δ = 0) only |
| Checking after every donor | — | yes, the guarantee holds at whichever donor you stop |

The two numbers answer different questions and must not be compared or mixed. With few donors the
claim about the measured donors can be high while the population claim is low (Tutorial 1).

For **planning**, `boundcell.design` gives the donor limit that no analysis can beat
(`max_population_claim`, `min_donors_any_analysis`), BoundCell's earliest possible stop
(`earliest_stop`), the most BoundCell can claim with perfect data (`perfect_data_ceiling`), and the
cost of sampling protection for claims about measured donors (`measured_donor_allowance`).
`design_table()` reproduces the look-up table of Box 1 of the paper.

## Writing the result into a paper

Name the claim, the error level, the number of donors, the score and the response definition.
Round guaranteed minima **down**. Templates (all `report()` methods produce them):

- Population: *"At least 23% of CD4 T cells responded to influenza (BoundCell, one-sided α = 0.05,
  8 paired donors, population claim)."*
- Measured donors: *"In these 8 patients, at least 63% of B cells responded to IFN-β (BoundCell
  claim about the measured donors, one-sided α = 0.05). This claim does not extend to other patients."*
- Not supported: *"The data did not support the claim that at least 20% of cells responded (after
  N paired donors the guaranteed minimum was L%; BoundCell population claim, one-sided α = 0.05)."*

More examples, including Methods text, are in [docs/reporting.md](docs/reporting.md).

## Before you use it: assumptions and limits

- **Paired design.** Each donor's cells are split into a control and a treated portion. (Designs in
  which each donor gives only one condition need at least twice as many donors and are not covered
  by version 0.1.0.)
- **Score and claim fixed in advance.** Choose the gene set (ideally from an external source such as
  MSigDB) and the claim (for example, "at least 20%") before looking at the data.
- **Time-matched control.** The control portion must be cultured for the same time as the treated
  portion and processed in the same batch, so that batch or culture effects cannot look like a
  response.
- **Independent donors.** Donors, patients or organoid lines are independent units; wells of one cell
  line are not.
- **Fixed recruitment order** for population claims; the order must not depend on the scores.
- **Unbiased cell capture.** If the treatment kills or enriches a subset of cells, the guarantee can
  fail. Check cell numbers per condition.
- **Population claims support only δ = 0** (any increase counts) and one-sided α = 0.05, exactly as in
  the paper. Claims about measured donors allow δ > 0 and other α.
- **Conservative by design.** BoundCell reports a guaranteed *minimum*, which is lower than counts of
  cells above a threshold. Those counts are not guarantees: when nothing changed, thresholding
  reported responding cells in most same-condition splits of the paper's data, BoundCell in 1 of 16,000.
- A claim that is **not supported** means "not enough evidence", not "no effect".

## Documentation and tutorials

- [docs/concepts.md](docs/concepts.md) — how BoundCell works, in plain words; the two limits; three
  kinds of users.
- [docs/api.md](docs/api.md) — every function with inputs, outputs and an example.
- [docs/faq.md](docs/faq.md) — why the numbers are lower than thresholding, what 3 donors can do, δ > 0,
  two-group designs, cells vs donors, choosing a score.
- [docs/reporting.md](docs/reporting.md) — sentences and Methods text.
- Tutorials (executed notebooks, also as Markdown) in [tutorials/](tutorials/):
  1. [A small study: 8 lupus patients](tutorials/01_small_study_kang.md)
  2. [Check after every donor: Randolph](tutorials/02_check_every_donor_randolph.md)
  3. [Designing a new experiment](tutorials/03_design_new_experiment.md)

## Example data

`examples/data/` holds per-cell score tables computed from public data; they are exactly the scores
used in the paper (donors renumbered 1..n; original identifiers are not included).

| File | Content | Source |
|---|---|---|
| `kang2018_bcells_ifna.tsv.gz` | B cells of 8 lupus patients, IFN-β (6 h) vs control; Hallmark interferon-α score | Kang HM et al. Multiplexed droplet single-cell RNA-sequencing using natural genetic variation. *Nat Biotechnol* 36, 89–94 (2018). [GEO GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583) |
| `kang2018_donor_key.tsv` | donor number, rank of the original identifier, cell numbers | |
| `randolph2021_cd4t_ifna.tsv.gz` | CD4 T cells of 90 donors, influenza vs mock (6 h); Hallmark interferon-α score | Randolph HE et al. Genetic ancestry effects on the response to viral infection are pervasive but cell type specific. *Science* 374, 1127–1133 (2021). [GEO GSE162632](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162632) |
| `randolph2021_donor_key.tsv` | donor number → position in the paper's primary recruitment order | |
| `randolph2021_primary_order.tsv` | the primary recruitment order (Fig. 2A) | |
| `randolph2021_orders.tsv.gz` | all 330 recruitment orders of the paper (order 0 = primary) | |

Gene set: MSigDB Hallmark `HALLMARK_INTERFERON_ALPHA_RESPONSE` (Liberzon A et al. *Cell Syst* 1,
417–425 (2015)). Each score is the equal-weight mean of log(1 + counts per 10,000) over the genes of
the set.

The BSD 3-Clause License covers the BoundCell software. The original datasets and gene sets
retain their own terms. See the [GEO data policy](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html)
and [MSigDB license terms](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp).
If you use the example scores, please cite the corresponding study and the Hallmark gene set paper.

## Citation

See `CITATION.cff`. Article details will be added on publication.

## Reproducibility

The algorithms in `boundcell/_frozen/` are copied unchanged (import paths only) from the analysis
code of the paper. `tests/` checks their integrity; `validation/` (in the source repository only)
checks bit-for-bit equivalence with the original code on 500 random inputs and reproduces the
paper's numbers. See [docs/provenance.md](docs/provenance.md).
