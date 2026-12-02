"""Reusable methods for sample-aware single-cell analysis."""

from .statistics import aggregate_counts, paired_comparison, rank_genes
from .trajectories import matched_program_scores, bin_trajectories
from .repertoire import clonotype_sharing
from .spatial import align_spots

__all__ = ["aggregate_counts", "paired_comparison", "rank_genes",
           "matched_program_scores", "bin_trajectories", "clonotype_sharing",
           "align_spots"]
