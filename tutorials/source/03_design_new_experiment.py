# %% [markdown]
# # Tutorial 3 — Designing a new experiment
#
# **What this tutorial answers:** *Before I start: how many donors do I need for my claim, should I
# spend my budget on donors or on cells, and what can I say if I can only afford 3 donors?*
#
# Everything here is for **paired designs**: each donor's cells are split into a control and a
# treated portion that are processed together. A response is any increase of a score fixed in
# advance (δ = 0), and the error level is one-sided α = 0.05.

# %%
import warnings
import numpy as np
import pandas as pd
import boundcell as bc
from boundcell import design

pd.set_option("display.precision", 3)

# %% [markdown]
# ## 1. What can N donors claim?
#
# `design_table` builds the look-up table of Box 1 in the paper:
#
# * **population, any analysis**: the most that *any* valid analysis can claim about the donor
#   population with N donors, even with perfect data: 0.05^(1/N);
# * **population, BoundCell**: the most BoundCell can claim with perfectly separated data (100 cells per
#   donor and condition);
# * **measured donors, simulated**: a claim about the N measured donors only, when every cell rises by
#   2 SD and 200 cells per donor and condition are measured (median of 300 simulated studies);
# * **measured donors, allowance**: how much the sampling protection costs for that claim (2ε).

# %%
box = design.design_table(donors=(3, 4, 6, 8, 10, 20), cells_per_donor=100, measured_cells=200,
                          measured_shift_sd=2.0, n_sim=300, seed=1)
shown = box.copy()
for col in shown.columns[1:]:
    shown[col] = (100 * shown[col]).map("{:.1f}%".format)
shown

# %% [markdown]
# Read it row by row. With **3 or 4 donors**, no analysis can claim that half of the cells respond in
# the population (at most 37% and 47%), and BoundCell cannot make any population claim. But a claim
# about those donors is as strong as with 20 donors (about 45%): it depends on cells, not on donors.
#
# The paper's Box 1 adds two columns from real studies (how often "at least 20%" and "at least 50%"
# were supported in three studies); those come from data and are not computed here.

# %% [markdown]
# ## 2. How many donors does my claim need?

# %%
need = design.min_donors_table(claims=(0.1, 0.2, 0.3, 0.5, 0.7, 0.9))
need["claim"] = need["claim"].map("at least {:.0%}".format)
need

# %% [markdown]
# * **any analysis, paired** — no analysis can do it with fewer donors (n ≥ ln α / ln q);
# * **any analysis, two-group (total)** — the same limit when each donor gives only one condition: at
#   least about twice as many donors;
# * **BoundCell, earliest stop** — the earliest donor at which BoundCell can support the claim (8 for 20%,
#   13 for 50%). This is where the first check goes.
#
# These are **necessary** numbers, not sample-size recommendations: real data need more donors when
# responses are partial or donors differ. They are reached only if the effect is large enough. The
# second limit: if every cell's score shifts by d standard deviations, no number of donors can
# guarantee more than 2Φ(d/2) − 1.

# %%
pd.DataFrame({"shift (SD)": [0.5, 1, 1.35, 2, 3],
              "most the data can ever guarantee": [f"{100 * design.effect_size_ceiling(d):.0f}%"
                                                   for d in (0.5, 1, 1.35, 2, 3)]})

# %% [markdown]
# So choose a claim within reach: a shift of 1 SD can never support "at least 50%".
#
# ## 3. Spend the budget on donors or on cells?
#
# **For population claims: donors.** We reuse the Randolph data of Tutorial 2 and its 330 frozen
# recruitment orders. For each order we keep at most *m* cells per donor and condition (a random,
# nested subsample) and record when "at least 20%" and "at least 50%" are first supported (Fig. 4A).

# %%
cells = bc.read_table("../examples/data/randolph2021_cd4t_ifna.tsv.gz")
orders = pd.read_csv("../examples/data/randolph2021_orders.tsv.gz", sep="\t")
with warnings.catch_warnings():
    warnings.simplefilter("ignore", bc.BoundCellWarning)
    bank = {int(d.donor_id): d for d in bc.from_table(cells, control_label="mock", treated_label="influenza")}

LEVELS = [5, 10, 20, 50, 100, None]           # None = all cells
rows = []
for r, g in orders.groupby("order"):
    ids = g.sort_values("position").donor.tolist()[:45]
    rng = np.random.default_rng([20261016, 0, r])   # the seeds of the paper's analysis
    perm = [(i, bank[i].control[rng.permutation(bank[i].control.size)],
             bank[i].treated[rng.permutation(bank[i].treated.size)]) for i in ids]
    for m in LEVELS:
        res = bc.population_claim([dict(donor_id=str(i), control=c[:m], treated=t[:m]) for i, c, t in perm])
        rows.append(dict(order=r, cells="all" if m is None else m,
                         donors_for_20=res.donors_needed(0.2), donors_for_50=res.donors_needed(0.5)))
fig4a = pd.DataFrame(rows)
fig4a.groupby("cells", sort=False)[["donors_for_20", "donors_for_50"]].median()

# %% [markdown]
# From about 20 cells per donor and condition, more cells barely change how many donors are needed
# (median 15 against 14 with all cells for "at least 50%"). Very few cells (5) cost a few donors.
#
# The reason is the donor limit: with a fixed budget of cells, the number of donors caps the claim.
# The same 960 cells per condition give very different ceilings depending on how they are split:

# %%
pd.DataFrame([dict(design=f"{n} donors x {m} cells",
                   **{"BoundCell, at most (perfect data)": f"{100 * design.perfect_data_ceiling(n, m):.0f}%"})
              for n, m in ((8, 120), (12, 80), (24, 40), (40, 24))])

# %% [markdown]
# **For claims about the measured donors: cells.** Here the sampling allowance shrinks with the number
# of cells per donor and condition:

# %%
pd.DataFrame({"cells per donor and condition": [20, 50, 100, 200, 300, 1000],
              **{f"allowance, {n} donors": [f"{100 * design.measured_donor_allowance(n, m):.0f} pp"
                                           for m in (20, 50, 100, 200, 300, 1000)] for n in (3, 8, 20)}})

# %%
print("cells per donor and condition for an allowance of at most 20 percentage points:",
      {n: design.cells_for_allowance(n, 0.2) for n in (3, 8, 13)})

# %% [markdown]
# ## 4. Only 3 donors: what can you say?
#
# **Cannot say:** anything about the share of responding cells in the donor population. With 3
# donors no analysis can guarantee more than 37%, and BoundCell needs at least 8 donors before it can
# support even "at least 20%".

# %%
print(f"any analysis, 3 donors: at most {100 * design.max_population_claim(3):.1f}%")
print(f"BoundCell, 3 donors, perfect data: at most {100 * design.perfect_data_ceiling(3):.1f}%")

# %% [markdown]
# **Can say:** what happened in those 3 donors, with a guarantee. As an illustration, take the first
# 3 donors of the Randolph primary order (this number is an illustration, not a result of the paper):

# %%
primary = orders[orders.order == 0].sort_values("position").donor.tolist()
three = [bank[i] for i in primary[:3]]
claim3 = bc.measured_donors_claim(three)
print(claim3)
print()
print(claim3.report(cells="CD4 T cells", response="responded to influenza"))

# %% [markdown]
# A correct small-study sentence names its scope ("in these 3 donors") and adds what a population
# claim would need: *"A claim about the donor population would need at least 8 paired donors
# (BoundCell, at least 20% of cells) — and at least 2 donors for any analysis."*
#
# ## 5. Checklist before the experiment
#
# * Use a **paired design**: split each donor's cells into control and treated portions and process
#   both portions in the same batch, at the same time point.
# * **Fix the score and the claim in advance** (for example, a published gene set such as an MSigDB
#   Hallmark set, and "at least 20%").
# * Use **independent donors** (donors, patients, organoid lines). Wells of one cell line are not
#   independent donors.
# * Fix the **recruitment order** and start checking at the earliest stop for your claim (8 donors for
#   20%); then check after every donor or every small batch.
# * Plan about **20 or more cells per donor and condition** for population claims, and a few hundred for
#   claims about the measured donors.

# %% [markdown]
# ### Consistency with the paper (Box 1, Supp. Table 1, Fig. 1B, Fig. 4A–B)

# %%
assert shown["population_any_analysis_max"].tolist() == ["36.8%", "47.3%", "60.7%", "68.8%", "74.1%", "86.1%"]
assert shown["population_boundcell_max"].tolist() == ["0.0%", "0.0%", "7.7%", "28.0%", "40.8%", "68.0%"]
box_last = [0.468, 0.462, 0.454, 0.448, 0.444, 0.431]       # Box 1, 2,000 simulated studies
assert max(abs(a - b) for a, b in zip(box.measured_minimum_simulated, box_last)) < 0.01  # Monte Carlo
assert design.min_donors_table(claims=(0.1, 0.2, 0.3, 0.5, 0.7, 0.9)).boundcell_earliest.tolist() == [7, 8, 9, 13, 22, 85]
assert [round(100 * design.effect_size_ceiling(d)) for d in (0.5, 1, 1.35, 3)] == [20, 38, 50, 87]
med = fig4a.groupby("cells", sort=False)[["donors_for_20", "donors_for_50"]].median()
assert med.loc[5].tolist() == [9, 18] and med.loc[20].tolist() == [8, 15] and med.loc["all"].tolist() == [8, 14]
assert [round(100 * design.perfect_data_ceiling(n, m)) for n, m in ((8, 120), (12, 80), (24, 40), (40, 24))] == [28, 50, 73, 81]
assert [design.cells_for_allowance(n, 0.2) for n in (3, 8, 13)] == [275, 324, 348]
print("All numbers agree with the paper.")
