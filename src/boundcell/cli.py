"""Command line interface: ``boundcell population | measured | design``.

All commands read and write tab-separated tables (one row per cell for the
input), so the tool can be used from R or any other environment.
"""

from __future__ import annotations

import argparse
import sys
import warnings

import pandas as pd

from . import __version__, design
from .io import from_table, read_table
from .measured import measured_donors_claim
from .population import batch_checks, population_claim
from .reporting import ceil_percent


def _add_input(p: argparse.ArgumentParser) -> None:
    p.add_argument("--input", required=True, help="TSV (or .csv/.parquet) with one row per cell")
    p.add_argument("--donor-col", default="donor", help="donor column (default: donor)")
    p.add_argument("--condition-col", default="condition", help="condition column (default: condition)")
    p.add_argument("--score-col", default="score", help="score column (default: score)")
    p.add_argument("--control", default="control", help="label of control cells (default: control)")
    p.add_argument("--treated", default="treated", help="label of treated cells (default: treated)")
    p.add_argument("--drop-nonfinite", action="store_true",
                   help="remove cells with missing scores (reported) instead of failing")
    p.add_argument("--output", help="write the per-donor table to this TSV")


def _donors(args, order=None):
    table = read_table(args.input)
    return from_table(table, args.donor_col, args.condition_col, args.score_col,
                      args.control, args.treated, order=order, drop_nonfinite=args.drop_nonfinite)


def _read_order(path: str, donor_col: str) -> list[str]:
    table = pd.read_csv(path, sep="\t", dtype=str, header=None)
    if table.shape[1] > 1 or str(table.iloc[0, 0]) == donor_col:
        table = pd.read_csv(path, sep="\t", dtype=str)
        if donor_col not in table.columns:
            raise ValueError(f"The order file needs a column {donor_col!r} (or a single column).")
        return table[donor_col].tolist()
    return table.iloc[:, 0].tolist()


def _population(args) -> int:
    order = _read_order(args.order, args.donor_col) if args.order else None
    donors = _donors(args, order)
    if args.checks:
        checks = args.checks
    elif args.first is not None or args.every is not None:
        checks = batch_checks(args.first or 1, args.every or 1, len(donors))
    else:
        checks = None
    result = population_claim(donors, claim=args.claim, checks=checks, alpha=args.alpha,
                              delta=args.delta)
    print(result.summary())
    print()
    print(result.report(cells=args.cells, response=args.response, decimals=args.decimals))
    if args.output:
        result.to_frame().to_csv(args.output, sep="\t", index=False)
        print(f"\nPath written to {args.output}")
    if args.plot:
        import matplotlib
        matplotlib.use("Agg")
        from .plotting import plot_population_path
        ax = plot_population_path(result)
        ax.figure.tight_layout()
        ax.figure.savefig(args.plot, dpi=200)
        print(f"Plot written to {args.plot}")
    return 0


def _measured(args) -> int:
    result = measured_donors_claim(_donors(args), alpha=args.alpha, delta=args.delta)
    print(result.summary())
    print()
    print(result.report(cells=args.cells, response=args.response, decimals=args.decimals))
    if args.output:
        result.per_donor.to_csv(args.output, sep="\t", index=False)
        print(f"\nPer-donor bounds written to {args.output}")
    return 0


def _design(args) -> int:
    table = design.design_table(args.donors, alpha=args.alpha, cells_per_donor=args.cells,
                                measured_cells=args.measured_cells)
    claims = design.min_donors_table(args.claims, alpha=args.alpha,
                                     cells_per_donor=args.claim_cells)
    shown = table.copy()
    # Upper limits and allowances are rounded up, as in the paper.
    for col in ("population_any_analysis_max", "population_boundcell_max", "measured_allowance"):
        shown[col] = shown[col].map(lambda v: ceil_percent(v, 1))
    shown.columns = ["donors", "population: any analysis, at most",
                     f"population: BoundCell, at most (perfect data, {args.cells} cells)",
                     f"measured donors: sampling allowance ({args.measured_cells} cells)"]
    print(f"What can N paired donors claim? (one-sided alpha = {args.alpha:g}, strict increase)")
    print(shown.to_string(index=False))
    print()
    claims_shown = claims.copy()
    claims_shown["claim"] = claims_shown["claim"].map(lambda v: f"at least {100 * v:.0f}%")
    claims_shown.columns = ["claim", "any analysis, paired",
                            f"BoundCell, earliest stop ({args.claim_cells} cells)"]
    print("Fewest donors for a population claim (necessary conditions, not recommendations)")
    print(claims_shown.to_string(index=False))
    if args.output:
        table.to_csv(args.output, sep="\t", index=False)
        print(f"\nDesign table written to {args.output}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="boundcell", description=(
        "Guaranteed share of responding cells in paired single-cell experiments."))
    parser.add_argument("--version", action="version", version=f"boundcell {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("population", help="claim about the donor population (check after every donor)")
    _add_input(p)
    p.add_argument("--order", help="file listing donors in recruitment order (one per line)")
    p.add_argument("--claim", type=float, default=0.2, help="claim as a fraction (default 0.2)")
    p.add_argument("--alpha", type=float, default=0.05,
                   help="one-sided error level, fixed in advance (default 0.05)")
    p.add_argument("--delta", type=float, default=0.0,
                   help="minimum rise that counts as a response, fixed in advance (default 0)")
    p.add_argument("--checks", type=int, nargs="+", help="donor counts at which to check")
    p.add_argument("--first", type=int, help="size of the first batch (with --every)")
    p.add_argument("--every", type=int, help="batch size after the first batch")
    p.add_argument("--plot", help="save a plot of the guaranteed minimum (PNG/PDF)")
    p.add_argument("--cells", default="cells", help="cell population named in the sentence")
    p.add_argument("--response", default="responded to the treatment", help="response named in the sentence")
    p.add_argument("--decimals", type=int, default=0, help="decimals in the sentence (rounded down)")
    p.set_defaults(func=_population)

    p = sub.add_parser("measured", help="claim about the measured donors only")
    _add_input(p)
    p.add_argument("--alpha", type=float, default=0.05, help="one-sided error level (default 0.05)")
    p.add_argument("--delta", type=float, default=0.0,
                   help="minimum rise that counts as a response (default 0)")
    p.add_argument("--cells", default="cells")
    p.add_argument("--response", default="responded to the treatment")
    p.add_argument("--decimals", type=int, default=0)
    p.set_defaults(func=_measured)

    p = sub.add_parser("design", help="what N donors can claim; fewest donors per claim")
    p.add_argument("--donors", type=int, nargs="+", default=[3, 4, 6, 8, 10, 20])
    p.add_argument("--claims", type=float, nargs="+",
                   default=[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9])
    p.add_argument("--alpha", type=float, default=0.05, help="one-sided error level (default 0.05)")
    p.add_argument("--cells", type=int, default=100, help="cells per donor and condition (perfect-data column)")
    p.add_argument("--claim-cells", type=int, default=200,
                   help="cells per donor and condition (earliest-stop column, default 200)")
    p.add_argument("--measured-cells", type=int, default=200, help="cells per donor and condition (allowance)")
    p.add_argument("--output", help="write the design table to this TSV")
    p.set_defaults(func=_design)
    return parser


def main(argv=None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    original_format = warnings.formatwarning
    with warnings.catch_warnings():
        warnings.simplefilter("always")
        warnings.formatwarning = lambda m, c, *a, **k: f"warning: {m}\n"
        try:
            return args.func(args)
        except (ValueError, TypeError, FileNotFoundError) as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 2
        finally:
            warnings.formatwarning = original_format


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
