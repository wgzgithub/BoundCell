# %% [markdown]
# # Tutorial 2 — Check after every donor and stop when the claim is supported (Randolph et al. 2021)
#
# **What this tutorial answers:** *How many donors does my claim need? Can I add donors one at a time
# and stop as soon as the claim is supported, without losing the error guarantee?*
#
# The data: CD4 T cells of 90 donors; each donor's blood cells were split into a mock-infected and an
# influenza-infected portion and measured 6 hours later (Randolph et al. 2021, *Science*,
# GEO GSE162632). The score, fixed in advance, is the MSigDB Hallmark interferon-α response (mean of
# log(1 + counts per 10,000) over the set).
#
# The pre-specified claim: **"at least 20% of CD4 T cells respond to influenza"** (a response is any
# increase of the score), about the donor population, at one-sided α = 0.05.

# %%
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import boundcell as bc

cells = bc.read_table("../examples/data/randolph2021_cd4t_ifna.tsv.gz")
order = pd.read_csv("../examples/data/randolph2021_primary_order.tsv", sep="\t").donor.tolist()
print(f"{cells.donor.nunique()} donors, {len(cells):,} cells")
print("recruitment order (first 10 donors):", order[:10])

# %% [markdown]
# ## The recruitment order is fixed before looking at the data
#
# Donors enter the analysis in a recruitment order fixed in advance. Here we use the primary order
# of the paper (`randolph2021_primary_order.tsv`) and a budget of 45 donors. In a real study, the
# order is simply the order in which donors are recruited and processed.

# %%
donors = bc.from_table(cells, donor="donor", condition="condition", score="score",
                       control_label="mock", treated_label="influenza", order=order[:45])

# %% [markdown]
# ## Checking after every donor
#
# Imagine running the experiment: after each new donor you rerun the analysis. Below we do exactly
# that for the first 10 donors.

# %%
for n in range(1, 11):
    r = bc.population_claim(donors[:n], claim=0.2)
    print(f"after donor {n:2d}: guaranteed minimum {100 * r.final_lower_bound:5.1f}%  "
          f"{'-> claim supported, stop' if r.supported else ''}")
    if r.supported:
        break

# %% [markdown]
# The claim is supported at the **8th donor**, with a guaranteed minimum of 23.4%. Seven donors can
# never be enough for "at least 20%" with this method: the first donor only sets up the evidence and
# each further donor can raise it by a limited factor (see Tutorial 3).
#
# In practice you do not need the loop: give all donors analysed so far, and `population_claim`
# reports the whole path and the stop. **Checking after every donor costs no error**: the guarantee
# holds at whichever donor the experiment stops.

# %%
result = bc.population_claim(donors, claim=0.2)
print(result)

# %%
ax = bc.plot_population_path(result)
ax.set_title("Randolph, CD4 T cells, influenza vs mock", fontsize=9)
plt.tight_layout()
plt.show()  # or: plt.savefig("randolph_path.pdf")

# %% [markdown]
# The blue line is what the experiment would have seen while it was running; it stops at donor 8.
# The grey dotted line continues the same order to 45 donors for display only (79.58% after 45 donors; the paper rounds this to 79.6%).
# The minimum need not rise at every donor: a new donor can weaken the evidence collected so far.

# %% [markdown]
# ## Several claims from the same path
#
# All claim levels are read from the same evidence, so you can read off when each one was reached
# without extra loss of the guarantee (Fig. 2D of the paper):

# %%
pd.DataFrame({"claim": [f"at least {q:.0%}" for q in (0.1, 0.2, 0.3, 0.5, 0.7, 0.8)],
              "first supported at donor": [result.donors_needed(q) or ">45" for q in (0.1, 0.2, 0.3, 0.5, 0.7, 0.8)]})

# %% [markdown]
# ## Batches of donors
#
# Donors are often processed in batches. Then the analysis is run after each batch: a first batch of
# 8 donors (the earliest point at which a 20% claim can be supported), and then a batch of `k` donors
# at a time. `batch_checks` builds the schedule.

# %%
for k in (1, 2, 5, 10):
    checks = bc.batch_checks(first=8, every=k, n_max=45)
    r = bc.population_claim(donors, claim=0.2, checks=checks)
    print(f"first batch 8, then batches of {k:2d}: checks at {checks[:5]}...  stop at {r.stop_n}")
coarse = bc.population_claim(donors, claim=0.2, checks=[10, 20, 30, 40, 45])
print(f"checks only at 10, 20, 30, 40, 45: stop at {coarse.stop_n}")

# %% [markdown]
# Here every batch size stops at 8 donors because the claim is already supported at the first check.
# With a coarse schedule (10, 20, 30, …) the experiment cannot stop before 10 donors. In simulations
# (Fig. 3B of the paper) batches of 5 cost on average under 2 extra donors and batches of 10 about 5.
#
# ## How to report the result
#
# Report the stop and the guaranteed minimum *at the stop*; the values after the stop are for display
# only.

# %%
print(result.report(cells="CD4 T cells", response="responded to influenza"))

# %% [markdown]
# Methods text: *"Donors were added in a recruitment order fixed in advance, and the BoundCell
# population claim (paired donors, one-sided α = 0.05, strict increase of the pre-specified Hallmark
# interferon-α score) was checked after every donor, starting at 8 donors; the experiment stopped at
# the first check at which the guaranteed minimum reached 20%."*
#
# **Note on rounding.** The guaranteed minimum at 8 donors is 23.44%. Round guaranteed minima *down*
# ("at least 23%", or 23.4%), never up.

# %% [markdown]
# ### Consistency with the paper (Fig. 2A, 2D)

# %%
assert result.stop_n == 8 and round(100 * result.reported_lower_bound, 1) == 23.4
assert round(100 * result.final_lower_bound, 1) == 79.6
assert [result.donors_needed(q) for q in (0.1, 0.2, 0.3, 0.5, 0.7)] == [7, 8, 9, 14, 28]
assert result.donors_needed(0.8) is None
assert coarse.stop_n == 10
print("All numbers agree with Fig. 2.")
