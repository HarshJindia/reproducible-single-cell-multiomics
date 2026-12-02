"""Generate an entirely synthetic example, with no research data or identifiers."""

from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from omics_workflows import (aggregate_counts, paired_comparison, rank_genes,
                             matched_program_scores, bin_trajectories,
                             clonotype_sharing, align_spots)


def run(out: Path):
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(42)
    genes = [f"feature_{i:02d}" for i in range(12)]
    n = 720
    ids = pd.Index([f"cell_{i:04d}" for i in range(n)], name="cell_id")
    samples = np.repeat([f"sample_{i:02d}" for i in range(6)], n // 6)
    groups = np.tile(np.repeat(["A", "B"], n // 12), 6)
    pt = pd.Series(rng.uniform(0, 1, n), index=ids)
    clone_ids = rng.integers(0, 16, n) + np.where(groups == "B", 2 * (np.arange(n) // (n // 6) + 1), 0)
    meta = pd.DataFrame({"sample": samples, "group": groups,
                         "clone": [f"clone_{i}" for i in clone_ids]}, index=ids)
    lam = np.full((n, len(genes)), 3.0)
    lam[groups == "A", :4] = 5.0
    counts = pd.DataFrame(rng.poisson(lam), index=ids, columns=genes)
    bulk, qc = aggregate_counts(counts, meta, ["sample", "group"], min_cells=20)
    bulk.to_csv(out / "pseudobulk_counts.csv")
    qc.to_csv(out / "pseudobulk_qc.csv")
    logcpm = np.log2(1 + bulk.div(bulk.sum(axis=1), axis=0) * 1e6)
    long = logcpm.reset_index().melt(id_vars=["sample", "group"], var_name="gene", value_name="logcpm")
    paired = paired_comparison(long, sample="sample", group="group", value="logcpm",
                               a="A", b="B", feature="gene")
    paired.to_csv(out / "paired_comparison.csv", index=False)
    rank_genes(paired.rename(columns={"feature": "gene", "mean_difference": "log2fc"})).to_csv(
        out / "ranked_features.csv", index=False)
    rna = pd.DataFrame(rng.normal(size=(n, len(genes))), index=ids, columns=genes)
    atac = pd.DataFrame(rng.normal(size=(n, len(genes))), index=ids, columns=genes)
    rna.loc[:, genes[:4]] += 2.4 * pt.to_numpy()[:, None]
    atac.loc[:, genes[:4]] += 1.7 * pt.to_numpy()[:, None] - 0.2
    scores, coverage = matched_program_scores(rna, atac, pt, {"Program 1": genes[:4], "Program 2": genes[4:8]})
    coverage.to_csv(out / "matched_feature_coverage.csv", index=False)
    curves = bin_trajectories(scores, ["program", "modality"], bins=10, min_cells=20)
    curves.to_csv(out / "trajectory_bins.csv", index=False)
    sharing = clonotype_sharing(meta)
    sharing.to_csv(out / "clonotype_sharing.csv", index=False)
    coordinates = pd.DataFrame({"x": rng.normal(size=n), "y": rng.normal(size=n)}, index=ids)
    _, xy, spatial_qc = align_spots(rna, coordinates.sample(frac=1, random_state=42))
    pd.DataFrame([spatial_qc]).to_csv(out / "spatial_alignment_qc.csv", index=False)

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5), layout="constrained")
    fig.suptitle("Sample-aware omics workflows | synthetic demonstration", fontsize=17, fontweight="bold")
    ax = axes[0, 0]
    row = paired.sort_values("mean_difference")
    ax.barh(row.feature, row.mean_difference, color=np.where(row.mean_difference >= 0, "#236B8E", "#C47850"))
    ax.axvline(0, color="#444", lw=.8)
    ax.set(title="A. Paired sample-level effects", xlabel="Mean logCPM difference (A - B)")
    ax = axes[0, 1]
    for label, sub in curves[curves.program == "Program 1"].groupby("modality"):
        sub = sub.sort_values("relative_pseudotime")
        color = {"RNA": "#236B8E", "ATAC": "#C47850"}[label]
        ax.plot(sub.relative_pseudotime, sub["mean"], label=label, color=color, marker="o")
        ax.fill_between(sub.relative_pseudotime, sub["mean"] - sub["sem"], sub["mean"] + sub["sem"], color=color, alpha=.15)
    ax.legend(frameon=False)
    ax.set(title="B. Matched modality trajectory", xlabel="Relative pseudotime", ylabel="Mean standardized score")
    ax = axes[1, 0]
    ax.bar(sharing["sample"], sharing.jaccard, color="#397F70")
    ax.set_ylim(0, 1.05)
    ax.tick_params(axis="x", rotation=30)
    ax.set(title="C. Within-sample clone overlap", ylabel="Jaccard index")
    ax = axes[1, 1]
    dots = ax.scatter(xy.x, xy.y, c=rna.loc[xy.index, genes[0]], cmap="viridis", s=12, alpha=.85)
    fig.colorbar(dots, ax=ax, label="Normalized feature value")
    ax.set(title="D. Exact-ID spatial alignment", xlabel="Synthetic x", ylabel="Synthetic y", aspect="equal")
    fig.savefig(out / "overview.png", dpi=180, facecolor="white")
    plt.close(fig)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results/demo"))
    print(run(parser.parse_args().out))
