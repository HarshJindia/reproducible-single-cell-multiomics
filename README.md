# Matched single-cell multi-omics workflows

Compare RNA and ATAC program scores on the same matched cells and shared features. Preserve feature coverage and support exploratory visualization of existing Seurat annotations.

![Synthetic example](examples/output/overview.svg)

*Illustrative synthetic results only; no private research data or unpublished findings.*

## Repository contents

- `multiomics.py`: reusable analysis functions
- `run_demo.py`: deterministic synthetic demonstration
- `examples/output/`: generated example figure and tables
- `tests/`: validation of important edge cases
- `R/`: optional R workflows

## Quick start

```bash
git clone https://github.com/HarshJindia/reproducible-single-cell-multiomics.git
cd reproducible-single-cell-multiomics
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python -m unittest discover -s tests -v
python run_demo.py
```

## Inputs and outputs

Normalized cell-by-feature RNA and ATAC matrices; pseudotime series indexed by cell ID; named gene sets. The Seurat and Shiny templates accept a local Seurat object or an embedding table.

Optional `R/seurat_feature_plots.R` and `R/shiny_app.R` require Seurat, ggplot2, and shiny; these R templates are not runtime-tested here.

## Interpretation and limitations

Separately standardized modalities describe relative variation, not the same absolute measurement. Matching is via exact common IDs. The synthetic plot does not establish biological concordance.

The Python example uses arbitrary identifiers and fixed random seeds; the tests check data integrity, not biological validation. The workflow is adapted from transferable analysis methods, with institution-specific code, sensitive metadata, and research datasets excluded.

[Back to the computational biology portfolio](https://github.com/HarshJindia)

## Related projects

For sample-level statistics, see [pseudobulk differential expression](https://github.com/HarshJindia/pseudobulk-differential-expression). For common pseudotime binning, see [trajectory and pseudotime analysis](https://github.com/HarshJindia/trajectory-pseudotime-analysis). The former consolidated portfolio snapshot is preserved in repository history.

## Development history

The underlying research workflow predates this public repository. Related original analysis scripts in the HPC source archive have recorded last-modified dates of **July 20, August 19, September 30, and November 20, 2026**. The portable implementation, synthetic demonstration and documentation were prepared for public release on **December 2, 2026**. Git commits record the portfolio publication and refactoring rather than the dates of the original research. Archive timestamps indicate recorded source-file modification dates, not a complete version history.
