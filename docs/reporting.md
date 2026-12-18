# Reporting BoundCell results in a paper

Every BoundCell number needs its context: **which claim** (about the measured donors or about the
population), **the error level**, **the number of donors**, **the score** and **the response
definition**. Numbers for the two kinds of claim must not be compared or combined.

## Rounding

A guaranteed minimum is a lower bound: round it **down** (`bc.floor_percent`). 23.44% becomes
"at least 23%" or "at least 23.4%"; 21.29% becomes "at least 21%" or "21.2%", not 21.3%.

## Results sentences

The `report()` methods write these sentences from the result; the numbers below are the examples of
the tutorials.

**Population claim, supported**

> At least 23% of CD4 T cells responded to influenza (BoundCell population claim, one-sided α = 0.05,
> strict increase, 8 paired donors, checked after every donor).

**Population claim, not supported**

> The data did not support the claim that at least 20% of cells responded: after N paired donors the
> guaranteed minimum was L% (BoundCell population claim, one-sided α = 0.05, strict increase; not
> enough evidence).

**Claim about the measured donors**

> In these 8 patients, at least 63% of B cells responded to IFN-β (BoundCell claim about the measured
> donors, one-sided α = 0.05). This claim does not extend to other patients.

**Small study, with the population requirement**

> In these 3 donors, at least X% of cells responded (BoundCell claim about the measured donors,
> one-sided α = 0.05). A claim about the donor population would need at least 8 paired donors
> (BoundCell, at least 20% of cells).

**Several claim levels from one path**

> The guaranteed minimum reached 20% at 8 donors and 50% at 14 donors (BoundCell population claim,
> one-sided α = 0.05, checked after every donor; all levels read from one confidence sequence).

**Two scores, error level divided**

> At least X% of cells responded by the interferon score and at least Y% by the activation score
> (BoundCell population claims, one-sided α = 0.025 each, 0.05 in total).

## Methods paragraph (template)

> **Responding cells.** For each cell we computed a score fixed before the analysis: the
> equal-weight mean of log(1 + counts per 10,000) over the genes of [gene set, source]
> ([k] of [K] genes present; absent genes were omitted). A cell was counted as responding if its score
> under treatment exceeded its score under control (strict increase, δ = 0) [or: by more than δ = …,
> fixed in advance]. Because control and treated cells are different cells, the share of responding
> cells is not identified; we report the guaranteed minimum over all pairings consistent with the data
> (BoundCell v0.2.0).
>
> **Population claim.** Donors were the independent units and were added in a recruitment order fixed
> in advance. We pre-specified the claim that at least [q] of cells respond and checked the BoundCell
> population claim (paired-donor confidence sequence, one-sided α = 0.05 [or: α divided equally
> among the k scores, cell types or directions claimed]) after every donor from the [8]th onwards
> [or: after batches of k donors], stopping at the first check at which the guaranteed minimum reached
> [q]. The guarantee holds at the data-dependent stopping point.
>
> **Claim about the measured donors.** For each donor, control and treated score distributions
> received simultaneous Dvoretzky–Kiefer–Wolfowitz bands at α/n (split equally between conditions),
> and the donors' guaranteed minima were averaged with equal weights (one-sided α = 0.05). This claim
> concerns only the n donors measured.

## What to state alongside

- The design: paired (each donor's cells split into control and treated portions), time-matched
  control, same batch.
- Cells per donor and condition (median and range), and any donor without cells in a condition.
- That the score, the claim, the error level, δ and the recruitment order were fixed in advance.
- For a sample-size justification (e.g. Nature Reporting Summary): the claim, the earliest stop
  (`design.earliest_stop`), the donor budget, and the stopping rule.
