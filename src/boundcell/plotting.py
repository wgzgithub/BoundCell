"""Plot the guaranteed minimum against the number of donors (needs matplotlib)."""

from __future__ import annotations


def plot_population_path(result, ax=None, claim: float | None = None, show_after_stop: bool = True,
                         color: str = "#2a6fb0", label: str | None = None):
    """Draw the guaranteed minimum after each donor, the claim line and the stop.

    Parameters
    ----------
    result:
        A :class:`boundcell.PopulationClaimResult`.
    ax:
        Matplotlib axes (a new figure is created if omitted).
    claim:
        Claim line to draw (default: the result's claim).
    show_after_stop:
        Draw the path after the stop as a grey dotted line (display only).
    """
    try:
        import matplotlib.pyplot as plt
    except ImportError as exc:  # pragma: no cover - depends on the environment
        raise ImportError("Plotting needs matplotlib: pip install 'boundcell[plot]'") from exc
    if ax is None:
        _, ax = plt.subplots(figsize=(4.2, 3.0))
    claim = result.claim if claim is None else claim
    n = list(range(1, result.n_donors + 1))
    lb = [100 * v for v in result.lower_bounds]
    stop = result.stop_n if result.supported else result.reported_n
    ax.plot(n[:stop], lb[:stop], color=color, lw=1.6, label=label, zorder=3)
    if show_after_stop and stop < result.n_donors:
        ax.plot(n[stop - 1:], lb[stop - 1:], color="#8f8e89", lw=1.0, ls=":", zorder=2,
                label="after the stop (display only)")
    ax.axhline(100 * claim, color="#8f8e89", lw=0.7, ls=(0, (3, 2)), zorder=1)
    ax.text(result.n_donors + 0.4, 100 * claim - 1.5, f"claim ≥{claim:.0%}", fontsize=8,
            color="#55544f", ha="right", va="top")
    marker = "o" if result.supported else "X"
    ax.plot([stop], [lb[stop - 1]], marker, color=color, ms=6, mec="white", zorder=4)
    from .reporting import floor_percent
    note = (f"supported at {stop} donors ({floor_percent(result.lower_bounds[stop - 1], 1)})"
            if result.supported
            else f"not enough evidence at {stop} donors")
    ax.annotate(note, (stop, lb[stop - 1]), xytext=(6, -12), textcoords="offset points",
                fontsize=8, color=color)
    ax.set_xlim(0.5, result.n_donors + 0.5)
    ax.set_ylim(0, 100)
    ax.set_xlabel("Donors analysed")
    ax.set_ylabel("Guaranteed minimum (%)")
    ax.spines[["top", "right"]].set_visible(False)
    return ax
