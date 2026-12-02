"""Count aggregation, paired sample summaries, and ranked gene lists."""

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon


def aggregate_counts(counts: pd.DataFrame, meta: pd.DataFrame, group_by,
                     min_cells=20):
    """Sum integer cell-by-feature counts within biological sample groups.

    Both tables must have the same unique cell IDs. Returns sample-by-feature
    counts and an aligned QC table. Groups below min_cells are omitted.
    """
    if isinstance(group_by, str):
        group_by = [group_by]
    group_by = list(group_by)
    if not group_by or min_cells < 1:
        raise ValueError("Specify grouping columns and a positive minimum")
    if not counts.index.is_unique or not meta.index.is_unique or not counts.columns.is_unique:
        raise ValueError("Cell IDs and feature IDs must be unique")
    if set(counts.index) != set(meta.index):
        raise ValueError("Counts and metadata must contain identical cell IDs")
    meta = meta.loc[counts.index, group_by]
    if meta.isna().any().any():
        raise ValueError("Missing sample/group labels")
    x = counts.to_numpy(dtype=float)
    if not np.isfinite(x).all() or (x < 0).any() or not np.equal(x, np.floor(x)).all():
        raise ValueError("Use finite, nonnegative integer raw counts")
    grouped = counts.groupby([meta[c] for c in group_by], observed=True, sort=True)
    n = grouped.size().rename("n_cells")
    pooled = grouped.sum().loc[n >= min_cells]
    qc = n.to_frame().assign(retained=n >= min_cells)
    return pooled, qc


def _benjamini_hochberg(p):
    p = np.asarray(p, dtype=float)
    q = np.full(p.shape, np.nan)
    ok = np.flatnonzero(np.isfinite(p))
    order = ok[np.argsort(p[ok])]
    if len(order):
        adj = p[order] * len(order) / np.arange(1, len(order) + 1)
        q[order] = np.minimum(1, np.minimum.accumulate(adj[::-1])[::-1])
    return q


def paired_comparison(table, *, sample, group, value, a, b, feature=None,
                      min_pairs=3):
    """Summarize paired biological samples using Wilcoxon signed-rank tests.

    Input must contain at most one value for each sample/group/feature.
    Difference is defined as group a minus group b. Missing pairs are excluded.
    This is for sample-level summaries, not cell-level count-model inference.
    """
    if a == b or min_pairs < 1:
        raise ValueError("Choose distinct groups and a positive minimum")
    keys = [sample, group] + ([feature] if feature else [])
    data = table.loc[table[group].isin([a, b]), keys + [value]].copy()
    if data[keys].isna().any().any() or data.duplicated(keys).any():
        raise ValueError("Expected unique, nonmissing sample/group/feature keys")
    rows = []
    subsets = data.groupby(feature, observed=True, sort=True) if feature else [("all", data)]
    for label, d in subsets:
        wide = d.pivot(index=sample, columns=group, values=value).reindex(columns=[a, b])
        wide = wide.replace([np.inf, -np.inf], np.nan).dropna()
        delta = wide[a] - wide[b]
        p = np.nan
        if len(delta) >= min_pairs:
            p = 1.0 if (delta == 0).all() else float(wilcoxon(delta).pvalue)
        rows.append({"feature": label, "n_pairs": len(delta),
                     "mean_difference": delta.mean(), "median_difference": delta.median(),
                     "p_value": p})
    out = pd.DataFrame(rows, columns=["feature", "n_pairs", "mean_difference",
                                      "median_difference", "p_value"])
    out["fdr"] = _benjamini_hochberg(out.p_value)
    return out


def rank_genes(de, *, gene="gene", effect="log2fc", p="p_value", method="effect"):
    """Create a deterministic complete ranked list for preranked enrichment.

    effect: signed log fold change; signed_logp: effect sign times magnitude
    times negative log10 p-value. No significance filter is applied.
    """
    t = de[[gene, effect, p]].dropna().copy()
    t = t.loc[np.isfinite(t[effect]) & np.isfinite(t[p])]
    if t[gene].duplicated().any() or t[gene].astype(str).str.strip().eq("").any():
        raise ValueError("Gene identifiers must be unique and nonempty")
    if not t[p].between(0, 1).all():
        raise ValueError("P-values must be in [0, 1]")
    if method == "effect":
        t["score"] = t[effect]
    elif method == "signed_logp":
        t["score"] = t[effect] * -np.log10(t[p].clip(lower=np.finfo(float).tiny))
    else:
        raise ValueError("Unknown ranking method")
    return t.sort_values(["score", gene], ascending=[False, True], kind="stable")[[gene, "score"]]
