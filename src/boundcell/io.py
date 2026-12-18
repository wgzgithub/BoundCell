"""Building BoundCell inputs from tables and AnnData objects."""

from __future__ import annotations

import warnings
from collections.abc import Iterable, Sequence
from pathlib import Path

import numpy as np
import pandas as pd

from ._inputs import BoundCellWarning, Donor, as_donors


def _round_trip_option() -> dict:
    # pandas >= 3.1 parses floats exactly by default and deprecates the option;
    # older versions need float_precision="round_trip" for exact values.
    major, minor = (int(x) for x in pd.__version__.split(".")[:2])
    return {} if (major, minor) >= (3, 1) else {"float_precision": "round_trip"}


def read_table(path) -> pd.DataFrame:
    """Read a TSV (default), CSV or Parquet file with one row per cell.

    Numbers are parsed with round-trip precision, so scores written by Python
    or R with full precision are read back exactly.
    """
    path = Path(path)
    suffixes = "".join(path.suffixes).lower()
    if suffixes.endswith(".parquet"):
        return pd.read_parquet(path)
    sep = "," if ".csv" in suffixes else "\t"
    return pd.read_csv(path, sep=sep, **_round_trip_option())


def _labels(series: pd.Series) -> list[str]:
    return sorted(map(str, series.dropna().unique()))


def from_table(df: pd.DataFrame, donor: str = "donor", condition: str = "condition",
               score: str = "score", control_label="control", treated_label="treated",
               order: Sequence | None = None, drop_nonfinite: bool = False) -> list[Donor]:
    """Build the donor list from a table with one row per cell.

    Parameters
    ----------
    df:
        One row per cell.
    donor, condition, score:
        Column names: donor (independent unit), condition label and the
        pre-specified response score.
    control_label, treated_label:
        Values of ``condition`` that mark control and treated cells. Rows with
        any other condition are ignored (with a warning).
    order:
        Recruitment order of the donors (a list of donor labels). Needed for
        population claims, where the order must be fixed before the scores are
        seen. If omitted, donors appear in the order of their first row.
    drop_nonfinite:
        Remove cells whose score is NaN or infinite (with a warning that says
        how many). By default such cells raise an error.

    Returns
    -------
    list of Donor
    """
    if not isinstance(df, pd.DataFrame):
        raise TypeError("df must be a pandas DataFrame with one row per cell.")
    missing = [c for c in (donor, condition, score) if c not in df.columns]
    if missing:
        raise ValueError(f"Column(s) {missing} not found. Available columns: {list(df.columns)}")
    cond = df[condition].astype(str)
    found = _labels(df[condition])
    for label, name in ((control_label, "control_label"), (treated_label, "treated_label")):
        if str(label) not in found:
            raise ValueError(f"{name}={label!r} does not occur in column {condition!r}. "
                             f"Found labels: {found}")
    if str(control_label) == str(treated_label):
        raise ValueError("control_label and treated_label must differ.")
    keep = cond.isin([str(control_label), str(treated_label)])
    if not keep.all():
        other = sorted(set(cond[~keep]))
        warnings.warn(f"{int((~keep).sum())} cells with other condition labels {other} were "
                      "ignored.", BoundCellWarning, stacklevel=2)
    data = df.loc[keep, [donor, score]].copy()
    data["_arm"] = np.where(cond[keep].eq(str(control_label)), "control", "treated")
    if data[donor].isna().any():
        raise ValueError(f"{int(data[donor].isna().sum())} cells have no donor label.")
    data["_donor"] = data[donor].astype(str)
    values = pd.to_numeric(data[score], errors="coerce").to_numpy(dtype=float)
    if pd.api.types.is_bool_dtype(data[score]):
        raise ValueError(f"Column {score!r} holds True/False values, not scores.")
    bad = ~np.isfinite(values)
    if bad.any():
        if not drop_nonfinite:
            raise ValueError(f"{int(bad.sum())} cells have a missing or non-numeric score in "
                             f"column {score!r}. BoundCell never imputes scores; remove these "
                             "cells or pass drop_nonfinite=True (and report how many).")
        warnings.warn(f"Removed {int(bad.sum())} cells with a missing or non-finite score.",
                      BoundCellWarning, stacklevel=2)
    data["_score"] = values
    data = data.loc[~bad]
    first_seen = list(dict.fromkeys(data["_donor"]))
    if order is None:
        ids = first_seen
    else:
        ids = [str(i) for i in order]
        if len(set(ids)) != len(ids):
            dup = sorted({i for i in ids if ids.count(i) > 1})
            raise ValueError(f"The order lists donor(s) {dup} more than once.")
        unknown = [i for i in ids if i not in set(first_seen)]
        if unknown:
            raise ValueError(f"The order names donor(s) with no cells in the table: {unknown}")
        left_out = [i for i in first_seen if i not in set(ids)]
        if left_out:
            warnings.warn(f"{len(left_out)} donor(s) in the table are not in the order and were "
                          f"left out: {left_out[:10]}{' ...' if len(left_out) > 10 else ''}",
                          BoundCellWarning, stacklevel=2)
    groups = {key: g["_score"].to_numpy(dtype=float) for key, g in data.groupby(["_donor", "_arm"], sort=False)}
    donors = [Donor(i, groups.get((i, "control"), np.empty(0)), groups.get((i, "treated"), np.empty(0)))
              for i in ids]
    return as_donors(donors)


def to_table(donors, donor: str = "donor", condition: str = "condition", score: str = "score",
             control_label: str = "control", treated_label: str = "treated") -> pd.DataFrame:
    """The inverse of :func:`from_table`: one row per cell."""
    rows = []
    for d in as_donors(donors):
        for label, values in ((control_label, d.control), (treated_label, d.treated)):
            rows.append(pd.DataFrame({donor: d.donor_id, condition: label, score: values}))
    return pd.concat(rows, ignore_index=True)


def _dense_columns(matrix, columns) -> np.ndarray:
    block = matrix[:, columns]
    if hasattr(block, "toarray"):
        block = block.toarray()
    return np.asarray(block, dtype=float)


def _row_sums(matrix) -> np.ndarray:
    sums = matrix.sum(axis=1)
    return np.asarray(sums, dtype=float).ravel()


def score_gene_set(adata, genes: Iterable[str], layer: str | None = None,
                   gene_symbols: str | None = None, total_counts: str | None = None,
                   min_fraction_present: float = 0.8) -> np.ndarray:
    """Per-cell gene-set score: mean of log1p(CP10K) over the genes of the set.

    This is the score of the paper: for every cell, raw counts are divided by
    the cell's total counts, multiplied by 10,000, log1p-transformed, and
    averaged with equal weights over the genes of the set found in the data.
    Genes absent from the data are left out (never imputed) with a warning.

    Parameters
    ----------
    adata:
        An AnnData object with raw counts in ``X`` or in ``layer``.
    genes:
        The gene set (fixed in advance, ideally from an external source such
        as MSigDB).
    layer:
        Layer holding raw counts (default ``X``).
    gene_symbols:
        Column of ``adata.var`` with gene symbols, if ``var_names`` are IDs.
    total_counts:
        Column of ``adata.obs`` with each cell's total counts. By default the
        row sums of the count matrix.
    min_fraction_present:
        Raise an error if fewer than this share of the genes are found.
    """
    matrix = adata.layers[layer] if layer is not None else adata.X
    names = (adata.var[gene_symbols] if gene_symbols is not None else adata.var_names).astype(str)
    genes = list(dict.fromkeys(str(g) for g in genes))
    if not genes:
        raise ValueError("The gene set is empty.")
    lookup = {}
    for i, name in enumerate(names):
        lookup.setdefault(name, []).append(i)
    ambiguous = [g for g in genes if len(lookup.get(g, [])) > 1]
    if ambiguous:
        raise ValueError(f"Gene name(s) {ambiguous} match several features; pass gene_symbols "
                         "or make the names unique.")
    present = [g for g in genes if g in lookup]
    absent = [g for g in genes if g not in lookup]
    if len(present) < min_fraction_present * len(genes):
        raise ValueError(f"Only {len(present)} of {len(genes)} genes were found in the data. "
                         "Check the gene identifiers (symbols vs Ensembl IDs).")
    if absent:
        warnings.warn(f"{len(absent)} of {len(genes)} genes are not in the data and were left out "
                      f"(no imputation): {absent[:10]}{' ...' if len(absent) > 10 else ''}",
                      BoundCellWarning, stacklevel=2)
    columns = [lookup[g][0] for g in present]
    if total_counts is not None:
        totals = adata.obs[total_counts].to_numpy(dtype=float)
    else:
        totals = _row_sums(matrix)
    if np.any(~np.isfinite(totals)) or np.any(totals <= 0):
        raise ValueError("Some cells have zero or missing total counts; remove them first.")
    counts = _dense_columns(matrix, columns)
    if np.any(counts < 0):
        raise ValueError("Negative values found: score_gene_set needs raw counts, not "
                         "normalised or scaled data.")
    if np.any(counts != np.round(counts)):
        warnings.warn("The matrix has non-integer values; score_gene_set expects raw counts. "
                      "Use the layer that holds raw counts.", BoundCellWarning, stacklevel=2)
    return np.log1p(counts * (10000.0 / totals[:, None])).mean(axis=1)


def from_anndata(adata, donor: str, condition: str, control_label, treated_label,
                 genes: Iterable[str] | None = None, score: str | None = None,
                 cell_type: str | None = None, cell_types=None, order: Sequence | None = None,
                 layer: str | None = None, gene_symbols: str | None = None,
                 total_counts: str | None = None, drop_nonfinite: bool = False) -> list[Donor]:
    """Build the donor list from an AnnData object.

    Give either ``genes`` (scored with :func:`score_gene_set`) or ``score`` (an
    existing column of ``adata.obs``). ``cell_type`` and ``cell_types`` restrict
    the analysis to one or more annotated cell types; the score is computed
    from all genes of every cell, so restricting before or after scoring gives
    the same values.
    """
    if (genes is None) == (score is None):
        raise ValueError("Give exactly one of genes (a gene set to score) or score "
                         "(an existing column of adata.obs).")
    obs = adata.obs
    for col in (donor, condition) + ((cell_type,) if cell_type else ()):
        if col not in obs.columns:
            raise ValueError(f"Column {col!r} not found in adata.obs. Available: {list(obs.columns)}")
    mask = np.ones(adata.n_obs, dtype=bool)
    if cell_types is not None:
        if cell_type is None:
            raise ValueError("cell_types needs cell_type, the obs column with the annotation.")
        wanted = [cell_types] if isinstance(cell_types, str) else list(cell_types)
        found = _labels(obs[cell_type])
        unknown = [c for c in wanted if str(c) not in found]
        if unknown:
            raise ValueError(f"Cell type(s) {unknown} not found in {cell_type!r}. Found: {found}")
        mask &= obs[cell_type].astype(str).isin([str(c) for c in wanted]).to_numpy()
    if not mask.any():
        raise ValueError("No cells left after the cell-type selection.")
    sub = adata[mask]
    if genes is not None:
        values = score_gene_set(sub, genes, layer=layer, gene_symbols=gene_symbols,
                                total_counts=total_counts)
    else:
        if score not in obs.columns:
            raise ValueError(f"Score column {score!r} not found in adata.obs.")
        values = sub.obs[score].to_numpy()
    table = pd.DataFrame({"donor": sub.obs[donor].astype(str).to_numpy(),
                          "condition": sub.obs[condition].astype(str).to_numpy(),
                          "score": values})
    return from_table(table, "donor", "condition", "score", str(control_label),
                      str(treated_label), order=order, drop_nonfinite=drop_nonfinite)
