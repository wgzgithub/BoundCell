# How BoundCell works

This page explains the ideas in plain words. The derivations are in Supplementary Note 1 of the
paper; the code is in `boundcell/_frozen/`.

## The problem

A single-cell experiment measures *different* cells under control and under treatment, because
sequencing destroys each cell it measures. We see two distributions of a score — one for control
cells, one for treated cells — but never how a single cell changed. Many pairings of control cells
with treated cells fit the same data, and they can imply very different shares of responding cells.

Example (Fig. 1A of the paper): 10 control cells score 1–10 and 10 treated cells score 5–14. If every
cell rose by 4, 100% of cells increased. If only the four lowest control cells jumped to the top
while the others stayed put, only 40% increased. Both pairings reproduce the measurements exactly.

BoundCell does not guess the pairing. It reports what **every** pairing consistent with the data
agrees on: the **guaranteed minimum** share of cells whose score went up.

## Step 1 — draw a line, count, take the line with the largest gap

Draw a horizontal line at some score value. Count the share of control cells at or below the line and
the share of treated cells at or below the line. If 80% of control cells but only 40% of treated
cells lie at or below the line, then at least 40% of cells must have crossed the line upwards, under
any pairing. Try every line and keep the one with the largest gap: that gap is the guaranteed
minimum for the measured cells. (In the example above it is 40%.)

Equal scores never count as a response: a cell must strictly increase, or increase by more than a
chosen δ. Ties, zeros and identical values are handled exactly.

This number describes the measured cells as if they were the whole distribution. It is called
*unprotected* in BoundCell's output.

## Step 2 — subtract the sampling allowance

Only a sample of each donor's cells was measured, so each measured distribution is a little off. BoundCell
widens each distribution by a band that contains the true distribution with high probability
(a Dvoretzky–Kiefer–Wolfowitz band) and repeats step 1 with the least favourable distributions inside
the bands. The result is lower but carries a guarantee: it is the *protected* minimum, the number to
report. The allowance shrinks as cells increase: keeping it below 20 percentage points takes 275
cells per donor and condition for 3 donors, 324 for 8 and 348 for 13 (`design.cells_for_allowance`).

`donor_bounds` gives both numbers for one donor. `measured_donors_claim` gives each donor an equal
share of the error budget (α/n), averages the donors' protected minima with equal weights, and makes
a claim **about the measured donors only**.

## From donors to the population

To say something about donors that were not measured, the donors themselves are the sample.
`population_claim` treats each donor as one independent piece of evidence:

1. Donors enter in a **recruitment order fixed in advance**.
2. For each donor, BoundCell reads the gap between control and treated cells at lines placed at the
   donor's own control-score quantiles, so differences in baseline between donors do not matter.
   Which quantile to read is chosen from the donors already seen, before the new donor is opened.
3. The evidence accumulates like a running bet against the hypothesis "fewer than q of cells
   respond". The first donor only sets up the bet. When the bet has grown 20-fold (1/α with
   α = 0.05), the hypothesis is rejected and "at least q" is supported.
4. The guaranteed minimum after each donor is the largest q that has been rejected. It is valid for
   all claim levels at once, so several claims can be read from the same path.
5. Because the evidence is a running bet, the guarantee holds **at whichever donor you stop**, even if
   you decided to stop because the claim was just supported. Checking after every donor costs no error.

Each donor can raise the evidence by a limited factor, so BoundCell cannot support "at least 20%"
before the 8th donor, or "at least 50%" before the 13th (`design.earliest_stop`). The population claim
is frozen at one-sided α = 0.05 and counts any increase (δ = 0), exactly as in the paper.

## Two limits that no analysis can beat

Both concern claims "at least q of cells respond" about the donor population.

- **Limit 1 — donors.** Even with perfect data, a population could contain full responders and
  non-responders, with responders just below q. All N sampled donors would then look like full
  responders with probability up to qᴺ. To rule this out at level α, qᴺ ≤ α is needed: with N donors,
  no analysis can claim more than α^(1/N) — 37% with 3 donors, 69% with 8, 86% with 20
  (`design.max_population_claim`). More cells do not move this limit.
- **Limit 2 — effect size.** Unpaired data can never guarantee more than the largest gap of step 1,
  even with unlimited donors and cells. If every cell rises by d standard deviations, that is
  2Φ(d/2) − 1: 20% for 0.5 SD, 38% for 1 SD, 87% for 3 SD (`design.effect_size_ceiling`).

BoundCell's own minimum (8 donors for 20%) is higher than limit 1 (2 donors). Reaching limit 1
requires an analysis that spends almost all of its error budget on perfectly separated,
all-or-nothing data. BoundCell does not assume such data, works when responses are partial and
donors differ, and keeps its guarantee at any stopping point.

Both limits are necessary conditions, not predictions: real studies need more donors when responses
are partial or donors differ.

## Three kinds of users

Whatever the number of donors, BoundCell tells you what you can say and how to say it.

| You have | Typical donors | What BoundCell gives you |
|---|---|---|
| A small study | 2–4 | A guaranteed claim about the donors you measured (Kang: "in these 8 patients at least 63%"); a check that you do not count responses that are not there; how many donors a population claim would need. |
| A new experiment to plan | 8–20 | Start at the earliest stop for your claim, check after every donor or small batch, stop when the claim is supported. Spend the budget on donors, not on cells. |
| A large cohort | tens to hundreds | A guaranteed share of responding cells for the population, and how many donors that claim actually needed (in three studies "at least 20%" was supported at 8–9 donors). |

Small studies are the norm: in a survey of published paired stimulation studies the median number of
donors was 3. With 3 donors BoundCell does not say "you cannot conclude anything"; it says "you can
say this about your donors; to say it about the population, add donors".

## What BoundCell does not do

- It does not find *which* cells responded; it bounds *how many*.
- It does not choose the score or the claim; both must be fixed in advance.
- It does not correct for selective cell death or capture (if the treatment removes low-scoring cells,
  the guarantee can fail).
- It does not turn wells of one cell line into independent donors.
