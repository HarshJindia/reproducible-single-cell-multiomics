"""Matched-cell program scores and common pseudotime binning."""

import numpy as np
import pandas as pd


def matched_program_scores(rna, atac, pseudotime, programs, min_genes=2):
    """Compute separately standardized scores on identical cells and genes.

    RNA and ATAC inputs are cell-by-gene matrices of appropriately normalized
    values. Pseudotime is a Series indexed by cell ID. Scores represent relative
    variation within each modality, not comparable absolute measurements.
    Returns long-format scores and gene-coverage QC.
    """
    if min_genes < 1:
        raise ValueError("min_genes must be positive")
    if any(not x.index.is_unique for x in (rna, atac, pseudotime)):
        raise ValueError("Cell IDs must be unique")
    if not rna.columns.is_unique or not atac.columns.is_unique:
        raise ValueError("Feature IDs must be unique")
    pt = pseudotime.loc[np.isfinite(pseudotime)]
    cells = pt.index.intersection(rna.index).intersection(atac.index)
    if len(cells) < 2:
        raise ValueError("Insufficient matched cells")
    mods = {"RNA": rna.loc[cells], "ATAC": atac.loc[cells]}
    standard = {k: (x - x.mean()) / x.std(ddof=1).replace(0, np.nan)
                for k, x in mods.items()}
    rows, qc = [], []
    for name, genes in programs.items():
        genes = sorted(set(genes))
        overlap = [g for g in genes if all(g in m and m[g].notna().all() for m in standard.values())]
        qc.append({"program": name, "requested": len(genes), "usable_shared": len(overlap),
                   "n_cells": len(cells), "genes": ";".join(overlap)})
        if len(overlap) < min_genes:
            continue
        for modality, z in standard.items():
            rows.append(pd.DataFrame({"cell_id": cells, "pseudotime": pt.loc[cells].to_numpy(),
                                      "program": name, "modality": modality,
                                      "score": z[overlap].mean(axis=1).to_numpy()}))
    columns = ["cell_id", "pseudotime", "program", "modality", "score"]
    return (pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=columns),
            pd.DataFrame(qc))


def bin_trajectories(table, group_by, *, pt="pseudotime", value="score", bins=20,
                     min_cells=20, bounds=None):
    """Summarize all groups on one common pseudotime scale.

    Bins with too few observations retain coverage counts and an NA mean.
    Means and standard errors here are descriptive, not donor-level inference.
    """
    if bins < 2 or min_cells < 1:
        raise ValueError("Invalid bin or minimum-cell setting")
    group_by = list(group_by)
    if not group_by:
        raise ValueError("At least one grouping column is required")
    d = table.loc[np.isfinite(table[pt]), group_by + [pt, value]].copy()
    if d.empty:
        raise ValueError("No finite pseudotime")
    low, high = bounds if bounds is not None else (d[pt].min(), d[pt].max())
    if not np.isfinite([low, high]).all() or high <= low or not d[pt].between(low, high).all():
        raise ValueError("Pseudotime range must be finite, nonconstant and cover the data")
    d["bin"] = np.minimum(bins - 1, np.floor(bins * (d[pt] - low) / (high - low))).astype(int)
    d[value] = d[value].replace([np.inf, -np.inf], np.nan)
    if d[group_by].isna().any().any():
        raise ValueError("Missing group labels")
    result = d.groupby(group_by + ["bin"], observed=True)[value].agg(
        n_cells="count", mean="mean", sem="sem").reset_index()
    grid = d[group_by].drop_duplicates().merge(pd.DataFrame({"bin": range(bins)}), how="cross")
    result = grid.merge(result, on=group_by + ["bin"], how="left")
    result["n_cells"] = result["n_cells"].fillna(0).astype(int)
    result["relative_pseudotime"] = (result["bin"] + .5) / bins
    result.loc[result.n_cells < min_cells, ["mean", "sem"]] = np.nan
    return result
