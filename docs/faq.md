# Frequently asked questions

## Why are BoundCell's numbers lower than counting cells above a threshold?

Because they answer a different question. Counting treated cells above, say, the 95th percentile of
the control cells *estimates* a share, with no guarantee: even when nothing changed, about 5% of cells
lie above that line by construction, and random noise adds more. In the paper's data, when each
donor's control cells were split into two halves so that nothing could have changed, thresholding at
the control's 95th percentile reported responding cells in 95% of the splits; BoundCell did so in
1 of 16,000 splits (Supplementary Fig. 3a).

BoundCell reports a guaranteed **minimum**: the smallest share consistent with every pairing of
control and treated cells, after an allowance for having measured only a sample of cells. It is
conservative by design. The gap to what the data can guarantee closes as cells per donor increase.

## I only have 3 donors. What can I do?

You can make a guaranteed claim **about those 3 donors**: `measured_donors_claim` ("in these 3
donors, at least …% of cells responded"). With a strong response and a few hundred cells per donor and
condition, such claims are about as strong as with 20 donors (Box 1: about 45% when every cell rises
by 2 SD and 200 cells are measured).

You cannot make a claim about the **donor population**. With 3 donors no analysis can guarantee more
than 37% for the population (`design.max_population_claim(3)`), and BoundCell needs at least 8 donors
before it can support "at least 20%" (`design.earliest_stop(0.2)`). Say what you can say about your
donors, and say how many donors a population claim would need. Tutorial 3, section 4, shows an example.

## Can I use δ > 0 (count only rises larger than δ)?

- **Claims about the measured donors and single donors: yes.** `measured_donors_claim(..., delta=0.5)`
  and `donor_bounds(..., delta=0.5)` count only rises larger than δ (in score units). Choose δ before
  looking at the data.
- **Population claims: no.** The frozen population inference used in the paper supports only δ = 0
  (any increase counts). Note that the analysis is unchanged by any order-preserving transformation
  applied to both portions of a donor (baseline, scale or batch shifts), which is exactly what makes
  δ = 0 robust; a δ > 0 would depend on the score's scale.

## My donors each received only one condition (two-group design). What then?

Version 0.1.0 covers only paired designs, where each donor's cells are split into a control and a
treated portion. In a two-group design the donor limit is much stricter: any analysis needs at least
about twice as many donors (for "at least 20%": 6 donors in total instead of 2,
`design.min_donors_two_group`), and the larger the differences in baseline between donors relative
to the effect, the harder it gets (Supplementary Fig. 1). A two-group analysis exists in the research
code of the paper and is planned for a later version (see `CHANGELOG.md`). If you can, split each
donor's sample.

## Does measuring more cells help?

- **For population claims: only up to a point.** The number of donors caps the claim (limit 1). In
  three studies, about 20 cells per donor and condition needed at most one donor more than all cells;
  from 100 cells the result was the same (Fig. 4A). With very few cells (5 per donor and condition) a
  few more donors are needed. Spend the budget on donors.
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
`design.effect_size_ceiling` that it is within reach. As a guide: 20–50% for mechanism or target
engagement; ≥ 50% for a broad response; ≥ 90% is very expensive in donors (BoundCell: about 85) and
often cannot be shown from unpaired single-cell data.

## Do I have to check after every donor?

No, but it is free: the guarantee holds at whichever donor you stop, so frequent checks cost analysis
runs, not error. Start at the earliest stop for your claim (8 donors for 20%). Batches of up to 5
donors cost on average under 2 extra donors in the paper's simulations; batches of 10 about 5
(`batch_checks`).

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
