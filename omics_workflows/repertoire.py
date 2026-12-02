"""Within-sample clonotype overlap using opaque clone identifiers."""

from itertools import combinations
import pandas as pd


def clonotype_sharing(meta, *, sample="sample", group="group", clone="clone"):
    """Compare sets of clone IDs between groups within each biological sample.

    One row per cell. Only nonempty clone IDs are considered. Returns shared
    clone counts, directional fractions and Jaccard overlap; no cross-sample
    pooling or inferred sequence identity is performed.
    """
    d = meta[[sample, group, clone]].dropna().copy()
    d = d.loc[d[clone].astype(str).str.strip().ne("")]
    rows = []
    for s, ss in d.groupby(sample, observed=True):
        sets = {g: set(x[clone]) for g, x in ss.groupby(group, observed=True)}
        for a, b in combinations(sorted(sets), 2):
            sa, sb = sets[a], sets[b]
            n = len(sa & sb)
            rows.append({"sample": s, "group_a": a, "group_b": b,
                         "unique_a": len(sa), "unique_b": len(sb), "shared": n,
                         "fraction_a": n / len(sa), "fraction_b": n / len(sb),
                         "jaccard": n / len(sa | sb)})
    return pd.DataFrame(rows, columns=["sample", "group_a", "group_b", "unique_a", "unique_b",
                                      "shared", "fraction_a", "fraction_b", "jaccard"])
