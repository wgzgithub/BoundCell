# Frequently asked questions

## Why are BoundCell's numbers lower than counting cells above a threshold?

Because they answer a different question. Counting treated cells above, say, the 95th percentile of
the control cells *estimates* a share, with no guarantee: even when nothing changed, about 5% of cells
lie above that line by construction, and random noise adds more. In the paper's data, when each
donor's control cells were split at random into two groups so that nothing could have changed,
thresholding at the control's 95th percentile reported responding cells in 95% of 16,000
evaluations; BoundCell did so in 1 (Fig. 5C).

BoundCell reports a guaranteed **minimum**: the smallest share consistent with every pairing of
control and treated cells, after an allowance for having measured only a sample of cells. It is
conservative by design. The gap to what the data can guarantee closes as cells per donor increase.

## I only have 3 donors. What can I do?

You can make a guaranteed claim **about those 3 donors**: `measured_donors_claim` ("in these 3
donors, at least …% of cells responded"). With a strong response and a few hundred cells per donor and
condition, such claims are about as strong as with 20 donors (about 45% when every cell rises by 2 SD
and 200 cells are measured; `design.simulate_measured_claim`).

You cannot make a claim about the **donor population**. With 3 donors no analysis can guarantee more
than 37% for the population (`design.max_population_claim(3)`), and BoundCell needs at least 8 donors
before it can support "at least 20%" (`design.earliest_stop(0.2)`). Say what you can say about your
donors, and say how many donors a population claim would need. Tutorial 3, section 4, shows an example.

## Can I use δ > 0 (count only rises larger than δ)?

Yes, for every kind of claim: `population_claim(..., delta=0.5)`, `measured_donors_claim(..., delta=0.5)`
and `donor_bounds(..., delta=0.5)` count only rises larger than δ, in score units.

- **Population claims:** fix δ before the analysis, like the score.
- **Claims about the measured donors and single donors:** the bounds hold for all values of δ at
  once, so δ may be chosen after seeing the data (for example, after looking at the whole curve of
  bounds against δ).

With δ = 0 the analysis is unchanged by any order-preserving transformation applied to both portions
of a donor (baseline, scale or batch shifts). A δ > 0 depends on the score's scale, so state it in the
units of the score.

## How do I set the error level α?

Every function takes `alpha` (one-sided, default 0.05), fixed before the analysis.

- **Several claim levels for one score** (for example "at least 20%" and "at least 50%") need no
  correction: all levels are read from one guaranteed path.
- **Several scores, cell types or directions** share the error level: for two scores use
  `alpha=0.025` for each. A decrease is analysed by reversing the sign of the score; if both
  directions are tested, each uses α/2.
- A smaller α needs more donors: `design.earliest_stop(0.2, alpha=0.025)` gives 9 donors instead of 8.

## My donors each received only one condition (two-group design). What then?

BoundCell covers paired designs, where each donor's cells are split into a control and a treated
portion. If you can, split each donor's sample.

## Does measuring more cells help?

- **For population claims: only up to a point.** The number of donors caps the claim (limit 1). In
  three studies, from 20 cells per donor and condition every study was within one donor of its value
  with all cells (Fig. 4A). With very few cells (5 per donor and condition) a few more donors are
  needed. For a fixed total number of cells, spreading them across more donors raised the bound
  (Fig. 4B). Spend the budget on donors.
- **For claims about the measured donors: yes.** The sampling allowance shrinks with cells per donor:
  keeping it below 20 percentage points takes 275 cells per donor and condition for 3 donors and 324
  for 8 (`design.cells_for_allowance`).

The three studies of the paper had strong responses; with weaker responses, more cells per donor may
be needed.

## How should I choose the score?

- **Fix it before looking at the data**, and say so. BoundCell's guarantee is about a fixed score.
- Use a score that measures **the response the study is about**, in the same cell type and at the same
  time point — for example, a published gene set (MSigDB Hallmark interferon-α response for an
  interferon stimulation, an external T-cell activation signature for TCR stimulation).
- Take the gene set **from outside your data** (a database or an independent study), not from genes
  selected as differentially expressed in the same data.
- The paper's score is the equal-weight mean of log(1 + counts per 10,000) over the gene set
  (`score_gene_set`). Genes absent from the data are left out, never imputed; report how many.
- Any score works mathematically, but the claim is only as meaningful as the score.

## How should I choose the claim q?

Pick it before the experiment, and check with `design.max_population_claim` and
`design.effect_size_ceiling` that it is within reach. A claim of 90% or more is very expensive in
donors (BoundCell: at least about 85) and often cannot be shown from single-cell data in which each
cell is measured in only one condition.

## Do I have to check after every donor?

No, but it is free: the guarantee holds at whichever donor you stop, so frequent checks cost analysis
runs, not error. Start at the earliest stop for your claim (8 donors for 20%). In the paper's
simulations, batches of up to 5 donors cost on average under 2 extra donors and batches of 10 about 5
(Fig. 3B; `batch_checks`).

## The claim was not supported. Does that mean there was no response?

No. "Not supported" means not enough evidence for this claim with these donors. The response may be
smaller than the claim, too variable between donors, or the study may need more donors.

## Can I compare a measured-donor claim with a population claim?

No. They answer different questions with different procedures. "In these 8 patients at least 63%" and
"in the population at least 26%" are both correct for Kang's data; the first is not an estimate of the
second.

## What independent unit should I use?

Donors, patients or organoid lines. Wells or plates of a single cell line are technical replicates,
not independent units, and do not support claims about a population.
