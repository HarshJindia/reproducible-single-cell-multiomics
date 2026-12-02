import unittest
import numpy as np
import pandas as pd
from multiomics import matched_program_scores


class WorkflowTests(unittest.TestCase):
    def test_matched_scores_drop_unshared_and_constant_features(self):
        rna = pd.DataFrame({"g": [1, 2, 3], "constant": [4, 4, 4]}, index=["a", "b", "c"])
        atac = pd.DataFrame({"g": [9, 3, 6], "constant": [1, 1, 1]}, index=["c", "a", "b"])
        s, qc = matched_program_scores(rna, atac, pd.Series([0., .5, 1.], index=rna.index), {"p": ["g", "constant", "missing"]}, min_genes=1)
        self.assertEqual(qc.loc[0, "usable_shared"], 1)
        self.assertEqual(len(s), 6)
        self.assertAlmostEqual(s.groupby("modality").score.mean().abs().max(), 0)


if __name__ == "__main__":
    unittest.main()
