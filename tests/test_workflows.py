import unittest
import numpy as np
import pandas as pd
from omics_workflows import (aggregate_counts, paired_comparison, rank_genes,
                             matched_program_scores, bin_trajectories,
                             clonotype_sharing, align_spots)


class WorkflowTests(unittest.TestCase):
    def test_aggregation_matches_ids_and_filters(self):
        counts = pd.DataFrame({"g": [1, 2, 3]}, index=["a", "b", "c"])
        meta = pd.DataFrame({"sample": ["B", "A", "A"]}, index=["c", "a", "b"])
        bulk, qc = aggregate_counts(counts, meta, "sample", min_cells=2)
        self.assertEqual(bulk.loc["A", "g"], 3)
        self.assertFalse(qc.loc["B", "retained"])
        with self.assertRaises(ValueError):
            aggregate_counts(counts, meta.iloc[:2], "sample")

    def test_pairs_drop_unmatched_and_handle_zero(self):
        t = pd.DataFrame({"s": [1, 1, 2, 2, 3], "g": ["A", "B", "A", "B", "A"], "v": [2, 2, 5, 5, 100]})
        x = paired_comparison(t, sample="s", group="g", value="v", a="A", b="B", min_pairs=2)
        self.assertEqual(x.loc[0, "n_pairs"], 2)
        self.assertEqual(x.loc[0, "p_value"], 1)
        self.assertEqual(x.loc[0, "fdr"], 1)

    def test_ranking_keeps_nonsignificant_genes_and_ties(self):
        t = pd.DataFrame({"gene": ["B", "A", "C"], "log2fc": [1, 1, -2], "p_value": [.9, .9, .01]})
        self.assertEqual(rank_genes(t).gene.tolist(), ["A", "B", "C"])
        self.assertEqual(len(rank_genes(t)), 3)

    def test_matched_scores_drop_unshared_and_constant_features(self):
        rna = pd.DataFrame({"g": [1, 2, 3], "constant": [4, 4, 4]}, index=["a", "b", "c"])
        atac = pd.DataFrame({"g": [9, 3, 6], "constant": [1, 1, 1]}, index=["c", "a", "b"])
        s, qc = matched_program_scores(rna, atac, pd.Series([0., .5, 1.], index=rna.index), {"p": ["g", "constant", "missing"]}, min_genes=1)
        self.assertEqual(qc.loc[0, "usable_shared"], 1)
        self.assertEqual(len(s), 6)
        self.assertAlmostEqual(s.groupby("modality").score.mean().abs().max(), 0)

    def test_common_bins_preserve_endpoint_and_minimum(self):
        t = pd.DataFrame({"g": ["A"] * 3, "pseudotime": [0, .1, 1], "score": [1, 3, 4]})
        s = bin_trajectories(t, ["g"], bins=2, min_cells=2)
        self.assertEqual(s.loc[s["bin"] == 0, "mean"].item(), 2)
        self.assertTrue(np.isnan(s.loc[s["bin"] == 1, "mean"].item()))

    def test_clones_not_pooled_across_samples(self):
        t = pd.DataFrame({"sample": [1, 1, 1, 2, 2], "group": ["A", "A", "B", "A", "B"], "clone": ["x", "y", "x", "y", "z"]})
        r = clonotype_sharing(t).set_index("sample")
        self.assertEqual(r.loc[1, "jaccard"], .5)
        self.assertEqual(r.loc[2, "shared"], 0)

    def test_spatial_alignment_is_exact(self):
        expr = pd.DataFrame({"g": [1, 2]}, index=["a", "b"])
        xy = pd.DataFrame({"x": [2, 1], "y": [5, 6]}, index=["b", "a"])
        _, coords, qc = align_spots(expr, xy)
        self.assertEqual(coords.loc["a", "x"], 1)
        self.assertEqual(qc["matched_spots"], 2)


if __name__ == "__main__":
    unittest.main()
