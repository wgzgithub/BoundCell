# %% [markdown]
# # Tutorial 1 — A small study: 8 lupus patients (Kang et al. 2018)
#
# **What this tutorial answers:** *I measured a few donors. What can I say about them, and what can I
# say about other patients?*
#
# The data: peripheral blood cells of 8 patients with systemic lupus erythematosus. Each patient's
# sample was split in two; one half was stimulated with interferon-β for 6 hours, the other half was
# left as a control (Kang et al. 2018, *Nature Biotechnology*, GEO GSE96583). We look at B cells and
# at one score fixed in advance: the MSigDB Hallmark interferon-α response, computed for every cell
# as the mean of log(1 + counts per 10,000) over the genes of the set.
#
# The question we ask: **what share of B cells responded, meaning that their score went up?**
#
# BoundCell can answer two different versions of this question:
#
# 1. **A claim about these 8 patients only** ("in these 8 patients, at least …% of B cells responded").
# 2. **A claim about the patient population** ("in patients like these, at least …%").
#
# The two answers are very different, and this tutorial shows why.

# %%
import numpy as np
import pandas as pd
import boundcell as bc
from boundcell import design

print("boundcell", bc.__version__)
cells = bc.read_table("../examples/data/kang2018_bcells_ifna.tsv.gz")
cells.head()

# %% [markdown]
# The table has one row per cell: the donor (patients are numbered 1–8), the condition and the
# score. `from_table` turns it into the list of donors that BoundCell works with.

# %%
donors = bc.from_table(cells, donor="donor", condition="condition", score="score",
                       control_label="control", treated_label="IFN-beta")
pd.DataFrame({"patient": [d.donor_id for d in donors],
              "control B cells": [d.control.size for d in donors],
              "stimulated B cells": [d.treated.size for d in donors]})

# %% [markdown]
# ## Step 1: one patient
#
# Different cells were measured in the two conditions, so we never see the same cell before and
# after. BoundCell therefore asks: *over all ways of pairing control cells with stimulated cells
# that fit the data, what is the smallest share of cells whose score went up?* That smallest share
# is the **guaranteed minimum**.
#
# For a single patient, `donor_bounds` gives it twice: for the measured cells as they are
# (*unprotected*), and after allowing for the fact that only a sample of cells was measured
# (*protected*). Only the protected number is a guarantee.

# %%
one = bc.donor_bounds(donors[0].control, donors[0].treated)
print(one)

# %% [markdown]
# ## Step 2: a claim about these 8 patients
#
# `measured_donors_claim` computes the protected minimum for every patient (each patient gets 1/8 of
# the error budget α = 0.05) and averages them with equal weights.

# %%
these8 = bc.measured_donors_claim(donors, alpha=0.05)
print(these8)

# %%
these8.per_donor[["donor_id", "n_control", "n_treated", "plugin_lower", "lower"]].round(3)

# %% [markdown]
# In these 8 patients, **at least 63% of B cells responded** to interferon-β. Without the sampling
# protection the patients' minima average 96%; the difference is the price of having measured only
# 32–495 cells per patient and condition.
#
# This claim is strong because each patient contributes many cells. But it describes only these 8
# patients. It says nothing about a ninth patient.

# %% [markdown]
# ## Step 3: a claim about future patients
#
# To speak about the patient population, the patients themselves become the sample. BoundCell's
# population claim adds patients one at a time in a recruitment order fixed in advance, and after
# each patient reports the guaranteed minimum for the population.

# %%
future = bc.population_claim(donors, claim=0.2)
print(future)
future.to_frame()[["n_donors", "lower_bound"]].round(4).T

# %% [markdown]
# For future patients, the guaranteed minimum is only about **26%** in this order. Kang's study has no
# recruitment order, so the paper reports the lowest bound over all 8! = 40,320 possible orders of the
# 8 patients (25.89%, reported as "at least 25%"; the median over orders is 26.0%):

# %%
import itertools, warnings
with warnings.catch_warnings():
    warnings.simplefilter("ignore", bc.BoundCellWarning)
    all_orders = [bc.population_claim([donors[i] for i in p]).final_lower_bound
                  for p in itertools.permutations(range(8))]
print(f"orders: {len(all_orders)}; median {100 * np.median(all_orders):.2f}%, "
      f"range {100 * min(all_orders):.2f}–{100 * max(all_orders):.2f}%; "
      f"'at least 20%' supported in {sum(v >= 0.2 for v in all_orders)} orders")

# %% [markdown]
# ## Why so much less for future patients?
#
# With 8 patients the population claim is capped **by the number of patients, not by the data**.
# Two limits show this:
#
# * **Any analysis**: with 8 donors, no valid analysis can guarantee more than 0.05^(1/8) ≈ 69% for
#   the population, however clear the data.
# * **BoundCell**: even if every stimulated cell scored above every control cell, BoundCell could
#   guarantee at most 28.2% with 8 patients and Kang's cell numbers, in any order.

# %%
print(f"any analysis, 8 donors: at most {100 * design.max_population_claim(8):.1f}%")
sizes = [(d.control.size, d.treated.size) for d in donors]
ceilings = [design.perfect_data_ceiling(8, [sizes[i] for i in p]) for p in itertools.permutations(range(8))]
print(f"BoundCell, perfectly separated data with Kang's cell numbers: at most "
      f"{bc.reporting.ceil_percent(max(ceilings), 1)} (highest over all orders, rounded up)")
print(f"donors BoundCell needs before it can support 'at least 50%': {design.earliest_stop(0.5)}")

# %% [markdown]
# Kang's data come within about 2 percentage points of what 8 patients can ever give. More cells per
# patient would not help the population claim; more patients would.
#
# ## How to report the result
#
# Say which claim you make, and give the error level, the number of donors and the definition of a
# response. BoundCell writes the sentences for you (percentages are rounded *down*, so the sentence
# never claims more than the guarantee):

# %%
print(these8.report(cells="B cells", response="responded to IFN-β", donors="patients"))
print()
print(future.report(cells="B cells", response="responded to IFN-β"))

# %% [markdown]
# A complete description for the Methods: *"Responding cells were defined as cells whose Hallmark
# interferon-α score (mean log1p CP10K over the gene set) increased (δ = 0). For the 8 patients
# measured we report the BoundCell claim about the measured donors (per-donor DKW protection at
# α/8, equal donor weights); for the patient population we report the BoundCell population claim
# (one-sided α = 0.05, donors as independent units)."*
#
# **Take-home:** a few donors can support a strong claim *about themselves*. A claim about other
# donors needs more donors — here at least 13 for "at least half of the cells".

# %% [markdown]
# ### Consistency with the paper (Fig. 4C)
# The cell below stops the notebook if any number differs from the published one.

# %%
assert round(100 * these8.lower, 1) == 63.3                      # these 8 patients: at least 63%
assert round(100 * these8.plugin_lower) == 96                    # without protection: 96%
assert bc.floor_percent(min(all_orders)) == "25%"                # future patients: at least 25%
assert f"{100 * np.median(all_orders):.1f}" == "26.0"             # median over orders: 26.0%
assert f"{100 * min(all_orders):.2f}–{100 * max(all_orders):.2f}" == "25.89–27.24"
assert sum(v >= 0.2 for v in all_orders) == 40320                # >=20% in every order
assert bc.reporting.ceil_percent(max(ceilings), 1) == "28.2%"    # 8-patient ceiling: 28.2%
assert design.earliest_stop(0.5) == 13
print("All numbers agree with Fig. 4C.")
