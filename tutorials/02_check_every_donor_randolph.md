# Tutorial 2 — Check after every donor and stop when the claim is supported (Randolph et al. 2021)

**What this tutorial answers:** *How many donors does my claim need? Can I add donors one at a time
and stop as soon as the claim is supported, without losing the error guarantee?*

The data: CD4 T cells of 90 donors; each donor's blood cells were split into a mock-infected and an
influenza-infected portion and measured 6 hours later (Randolph et al. 2021, *Science*,
GEO GSE162632). The score, fixed in advance, is the MSigDB Hallmark interferon-α response (mean of
log(1 + counts per 10,000) over the set).

The pre-specified claim: **"at least 20% of CD4 T cells respond to influenza"** (a response is any
increase of the score), about the donor population, at one-sided α = 0.05.


```python
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import boundcell as bc

cells = bc.read_table("../examples/data/randolph2021_cd4t_ifna.tsv.gz")
order = pd.read_csv("../examples/data/randolph2021_primary_order.tsv", sep="\t").donor.tolist()
print(f"{cells.donor.nunique()} donors, {len(cells):,} cells")
print("recruitment order (first 10 donors):", order[:10])
```

    90 donors, 138,801 cells
    recruitment order (first 10 donors): [74, 24, 70, 32, 34, 39, 46, 14, 19, 81]


## The recruitment order is fixed before looking at the data

Donors enter the analysis in a recruitment order fixed in advance. Here we use the primary order
of the paper (`randolph2021_primary_order.tsv`) and a budget of 45 donors. In a real study, the
order is simply the order in which donors are recruited and processed.


```python
donors = bc.from_table(cells, donor="donor", condition="condition", score="score",
                       control_label="mock", treated_label="influenza", order=order[:45])
```

    BoundCellWarning: 45 donor(s) in the table are not in the order and were left out: ['1', '2', '3', '6', '7', '10', '11', '12', '13', '15'] ...
      donors = bc.from_table(cells, donor="donor", condition="condition", score="score",


## Checking after every donor

Imagine running the experiment: after each new donor you rerun the analysis. Below we do exactly
that for the first 10 donors.


```python
for n in range(1, 11):
    r = bc.population_claim(donors[:n], claim=0.2)
    print(f"after donor {n:2d}: guaranteed minimum {100 * r.final_lower_bound:5.1f}%  "
          f"{'-> claim supported, stop' if r.supported else ''}")
    if r.supported:
        break
```

    after donor  1: guaranteed minimum   0.0%  
    after donor  2: guaranteed minimum   0.0%  
    after donor  3: guaranteed minimum   0.0%  
    after donor  4: guaranteed minimum   0.0%  
    after donor  5: guaranteed minimum   0.0%  
    after donor  6: guaranteed minimum   3.0%  
    after donor  7: guaranteed minimum  14.4%  
    after donor  8: guaranteed minimum  23.4%  -> claim supported, stop


The claim is supported at the **8th donor**, with a guaranteed minimum of 23.4%. Seven donors can
never be enough for "at least 20%" with this method: the first donor only sets up the evidence and
each further donor can raise it by a limited factor (see Tutorial 3).

In practice you do not need the loop: give all donors analysed so far, and `population_claim`
reports the whole path and the stop. **Checking after every donor costs no error**: the guarantee
holds at whichever donor the experiment stops.


```python
result = bc.population_claim(donors, claim=0.2)
print(result)
```

    BoundCell population claim (paired donors, one-sided alpha = 0.05, response: strict increase)
      claim: at least 20% of cells respond, about future donors
      donors given: 45; checks at: every donor from 1 to 45
      SUPPORTED at donor 8: guaranteed minimum 23.44%
      guaranteed minimum after all 45 donors (display only): 79.59%



```python
ax = bc.plot_population_path(result)
ax.set_title("Randolph, CD4 T cells, influenza vs mock", fontsize=9)
plt.tight_layout()
plt.show()  # or: plt.savefig("randolph_path.pdf")
```


    
![png](02_check_every_donor_randolph_files/02_check_every_donor_randolph_8_0.png)
    


The blue line is what the experiment would have seen while it was running; it stops at donor 8.
The grey dotted line continues the same order to 45 donors for display only (79.58% after 45 donors,
reported in the paper as 79.5%, rounded down).
The minimum need not rise at every donor: a new donor can weaken the evidence collected so far.

## Several claims from the same path

All claim levels are read from the same evidence, so you can read off when each one was reached
without extra loss of the guarantee (Fig. 2D of the paper):


```python
pd.DataFrame({"claim": [f"at least {q:.0%}" for q in (0.1, 0.2, 0.3, 0.5, 0.7, 0.8)],
              "first supported at donor": [result.donors_needed(q) or ">45" for q in (0.1, 0.2, 0.3, 0.5, 0.7, 0.8)]})
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>claim</th>
      <th>first supported at donor</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>at least 10%</td>
      <td>7</td>
    </tr>
    <tr>
      <th>1</th>
      <td>at least 20%</td>
      <td>8</td>
    </tr>
    <tr>
      <th>2</th>
      <td>at least 30%</td>
      <td>9</td>
    </tr>
    <tr>
      <th>3</th>
      <td>at least 50%</td>
      <td>14</td>
    </tr>
    <tr>
      <th>4</th>
      <td>at least 70%</td>
      <td>28</td>
    </tr>
    <tr>
      <th>5</th>
      <td>at least 80%</td>
      <td>&gt;45</td>
    </tr>
  </tbody>
</table>
</div>



## Setting the error level and the response definition

Both are fixed before the analysis; the paper used one-sided α = 0.05 and δ = 0. If a study claims
two scores on the same donors (for example this interferon score and a second, activation score),
each claim uses half of the error level, α = 0.025:


```python
half = bc.population_claim(donors, claim=0.2, alpha=0.025)
print(half.report(cells="CD4 T cells", response="responded to influenza"))
```

    At least 26% of CD4 T cells responded to influenza (BoundCell population claim, one-sided α = 0.025, strict increase, 10 paired donors, checked after every donor).


With α = 0.025 the claim is supported at donor 10 instead of 8. Several claim levels for the *same*
score (20%, 50%, …) need no such division.

To count only cells whose score rose by more than a set amount δ, give `delta` in the units of the
score (here the mean of log(1 + counts per 10,000) over the gene set; a donor's control cells have
an SD of about 0.06 in these units). For a population claim, δ must be fixed before the analysis,
like the score:


```python
pd.DataFrame([dict(delta=d, **{"supported at donor": r.stop_n or ">45",
                              "guaranteed minimum after 45 donors": bc.floor_percent(r.final_lower_bound, 1)})
              for d in (0.0, 0.1, 0.2, 0.3)
              for r in [bc.population_claim(donors, claim=0.2, delta=d)]])
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>delta</th>
      <th>supported at donor</th>
      <th>guaranteed minimum after 45 donors</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>0.0</td>
      <td>8</td>
      <td>79.5%</td>
    </tr>
    <tr>
      <th>1</th>
      <td>0.1</td>
      <td>9</td>
      <td>74.1%</td>
    </tr>
    <tr>
      <th>2</th>
      <td>0.2</td>
      <td>9</td>
      <td>65.3%</td>
    </tr>
    <tr>
      <th>3</th>
      <td>0.3</td>
      <td>12</td>
      <td>51.1%</td>
    </tr>
  </tbody>
</table>
</div>



The larger δ, the fewer cells count as responding and the more donors the claim needs.

## Batches of donors

Donors are often processed in batches. Then the analysis is run after each batch: a first batch of
8 donors (the earliest point at which a 20% claim can be supported), and then a batch of `k` donors
at a time. `batch_checks` builds the schedule.


```python
for k in (1, 2, 5, 10):
    checks = bc.batch_checks(first=8, every=k, n_max=45)
    r = bc.population_claim(donors, claim=0.2, checks=checks)
    print(f"first batch 8, then batches of {k:2d}: checks at {checks[:5]}...  stop at {r.stop_n}")
coarse = bc.population_claim(donors, claim=0.2, checks=[10, 20, 30, 40, 45])
print(f"checks only at 10, 20, 30, 40, 45: stop at {coarse.stop_n}")
```

    first batch 8, then batches of  1: checks at [8, 9, 10, 11, 12]...  stop at 8
    first batch 8, then batches of  2: checks at [8, 10, 12, 14, 16]...  stop at 8


    first batch 8, then batches of  5: checks at [8, 13, 18, 23, 28]...  stop at 8
    first batch 8, then batches of 10: checks at [8, 18, 28, 38, 45]...  stop at 8
    checks only at 10, 20, 30, 40, 45: stop at 10


Here every batch size stops at 8 donors because the claim is already supported at the first check.
With a coarse schedule (10, 20, 30, …) the experiment cannot stop before 10 donors. In simulations
(Fig. 3B of the paper) batches of 5 cost on average under 2 extra donors and batches of 10 about 5.

## How to report the result

Report the stop and the guaranteed minimum *at the stop*; the values after the stop are for display
only.


```python
print(result.report(cells="CD4 T cells", response="responded to influenza"))
```

    At least 23% of CD4 T cells responded to influenza (BoundCell population claim, one-sided α = 0.05, strict increase, 8 paired donors, checked after every donor).


Methods text: *"Donors were added in a recruitment order fixed in advance, and the BoundCell
population claim (paired donors, one-sided α = 0.05, strict increase of the pre-specified Hallmark
interferon-α score) was checked after every donor, starting at 8 donors; the experiment stopped at
the first check at which the guaranteed minimum reached 20%."*

**Note on rounding.** The guaranteed minimum at 8 donors is 23.44%. Round guaranteed minima *down*
("at least 23%", or 23.4%), never up.

### Consistency with the paper (Fig. 2A, 2D)


```python
assert result.stop_n == 8 and round(100 * result.reported_lower_bound, 1) == 23.4
assert bc.floor_percent(result.final_lower_bound, 1) == "79.5%"
assert half.stop_n == 10
assert [result.donors_needed(q) for q in (0.1, 0.2, 0.3, 0.5, 0.7)] == [7, 8, 9, 14, 28]
assert result.donors_needed(0.8) is None
assert coarse.stop_n == 10
print("All numbers agree with Fig. 2.")
```

    All numbers agree with Fig. 2.

