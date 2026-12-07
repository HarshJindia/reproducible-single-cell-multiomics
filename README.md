# Matched single cell multi-omics workflows

This workflow compares RNA and ATAC scores in matching cells. I wanted to keep the common features and make it easy to compare scores or visualize annotations from a Seurat object.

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

## Comparing the two modalities

RNA and ATAC are standardized separately, so the scores reflect relative differences within each modality. Cells are matched by their exact IDs. The plot uses simulated data to demonstrate how the comparison works.

The Python demo uses fixed random seeds and simulated IDs. The tests check matching and data handling; they do not validate the biological relationship between RNA and ATAC. No unpublished data or institution-specific code is included.

[Back to the computational biology portfolio](https://github.com/HarshJindia)

## Related projects

For sample-level statistics, see [pseudobulk differential expression](https://github.com/HarshJindia/pseudobulk-differential-expression). For common pseudotime binning, see [trajectory and pseudotime analysis](https://github.com/HarshJindia/trajectory-pseudotime-analysis). The former consolidated portfolio snapshot is preserved in repository history.

## Source notes

This example was adapted from earlier HPC workflows and uses public or simulated inputs. The [source history](historical-source/README.md) records the original file timestamps; Git commits record the public release.
