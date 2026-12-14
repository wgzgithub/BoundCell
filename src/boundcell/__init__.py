"""BoundCell: how many cells responded, guaranteed, and how many donors that claim needs.

Single-cell experiments measure different cells under control and treatment,
so which control cell "became" which treated cell is unknown. BoundCell
reports the share of responding cells that the data guarantee, with donors
as the independent units:

- :func:`population_claim`: a claim about the donor population, checked after
  every donor (frozen paired inference v3 + E1, one-sided alpha = 0.05, delta = 0);
- :func:`measured_donors_claim`: a claim about the measured donors only;
- :func:`donor_bounds`: bounds for one donor;
- :mod:`boundcell.design`: what a design with N donors can claim.
"""

from ._inputs import BoundCellWarning, Donor
from .donor import DonorBounds, donor_bounds
from .io import from_anndata, from_table, read_table, score_gene_set, to_table
from .measured import MeasuredDonorsResult, measured_donors_claim
from .population import (POPULATION_ALPHA, POPULATION_DELTA, PopulationClaimResult,
                         batch_checks, population_claim)
from .reporting import floor_percent
from . import design

__version__ = "0.1.0"


def plot_population_path(*args, **kwargs):
    """See :func:`boundcell.plotting.plot_population_path` (needs matplotlib)."""
    from .plotting import plot_population_path as _plot
    return _plot(*args, **kwargs)


__all__ = [
    "BoundCellWarning", "Donor", "DonorBounds", "MeasuredDonorsResult", "POPULATION_ALPHA",
    "POPULATION_DELTA", "PopulationClaimResult", "batch_checks", "design", "donor_bounds",
    "floor_percent", "from_anndata", "from_table", "measured_donors_claim",
    "plot_population_path", "population_claim", "read_table", "score_gene_set", "to_table",
    "__version__",
]
