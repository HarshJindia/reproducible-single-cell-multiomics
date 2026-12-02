# Reproducible single-cell and multi-omics workflows

**Donor-aware statistics · matched modality trajectories · immune repertoire summaries · spatial QC**

A collection of standalone methods adapted from computational biology analysis workflows. The focus is on preserving biological-sample structure, validating cell identifiers, exposing analysis assumptions and producing reusable outputs rather than relying on hard-coded research environments.

![Synthetic example of sample-aware omics workflows](examples/synthetic_output/overview.png)

*The figure and every example table are generated from a deterministic synthetic dataset. They are illustrative, not unpublished research findings or biological validation.*

## Workflows

| Method | Implementation | Key guardrail |
| --- | --- | --- |
| Pseudobulk and paired comparisons | [`statistics.py`](omics_workflows/statistics.py), [`paired_edger.R`](R/paired_edger.R) | Sum raw counts by biological replicate; match paired samples |
| Ranked gene-set analysis | [`rank_genes`](omics_workflows/statistics.py), [`preranked_gsea.R`](R/preranked_gsea.R) | Retain the full valid ranked list, report FDR |
| RNA/ATAC trajectory comparison | [`trajectories.py`](omics_workflows/trajectories.py) | Same cell IDs, same genes, separate within-modality scaling |
| Pseudotime inference | [`monocle3_pseudotime.R`](R/monocle3_pseudotime.R) | Explicit root and reachability QC |
| Immune repertoire overlap | [`repertoire.py`](omics_workflows/repertoire.py) | Never pool clone IDs across samples |
| Spatial transcriptomics alignment | [`spatial.py`](omics_workflows/spatial.py) | Exact spot identities, explicit coverage |
| Single-cell visualization | [`seurat_feature_plots.R`](R/seurat_feature_plots.R), [`shiny_app.R`](R/shiny_app.R) | Preserve original annotations; inspect present features |
| HPC reproducibility | [`demo.sbatch`](hpc/demo.sbatch) | Run tests before executing a job |

## Quick start

Python 3.10+ (the synthetic example and Python tests were run in a Python environment using NumPy, pandas, SciPy and Matplotlib):

```bash
git clone https://github.com/HarshJindia/reproducible-single-cell-multiomics.git
cd reproducible-single-cell-multiomics
python -m venv .venv
source .venv/bin/activate
pip install -e .
python -m unittest discover -s tests -v
python -m examples.run_demo --out results/demo
```

The synthetic demonstration writes eight CSV outputs and one overview plot. Committed outputs under [`examples/synthetic_output`](examples/synthetic_output/) illustrate the expected structure without external datasets.

## Data contracts

The Python functions use wide pandas DataFrames with immutable cell or spot identifiers as the index, columns representing features, and metadata indexed by the same identifiers. Raw pseudobulk input must contain finite integer counts; matched modality scores require normalized feature values. Group-level summaries use named columns rather than fixed cell types or research-specific labels.

| Workflow | Input | Output |
| --- | --- | --- |
| `aggregate_counts` | Raw counts, metadata, grouping columns | Retained sample-by-feature counts and group-size QC |
| `paired_comparison` | One measurement per sample/group/feature | Number of matched pairs, mean/median difference, P, FDR |
| `rank_genes` | Unique gene IDs, signed effect and P | Deterministic complete ranked list |
| `matched_program_scores` | Normalized RNA/ATAC matrices, pseudotime, gene sets | Long-format scores, shared feature coverage |
| `bin_trajectories` | Long-format scores on a common time axis | Bin means, descriptive SE, cell counts |
| `clonotype_sharing` | Sample, group and opaque clone ID | Within-sample overlap and Jaccard index |
| `align_spots` | Expression, coordinates | Exact-ID aligned matrices and coverage |

## Optional R workflows

Install Bioconductor packages `edgeR`, `fgsea`, `monocle3` as appropriate, together with `Seurat`, `ggplot2`, and `shiny` for the visualization scripts. Consult the usage header in each script for the input schema. These standalone R examples are provided as templates; this release's execution verification covers the Python package and synthetic demo, not R runtime execution.

For a local embedding explorer:

```r
shiny::runApp(source('R/shiny_app.R')$value)
```

Run the demo on a SLURM cluster after configuring the Python environment:

```bash
sbatch hpc/demo.sbatch
```

Set account and partition options according to your own cluster. No institutional paths, allocation IDs or credentials are included.

## Interpretation

- Cells are observations within biological replicates, not independent replicates for population-level inference. The Python paired tests operate on sample-level values; edgeR provides a count-based paired design for a formal expression comparison.
- RNA and ATAC program scores use separately standardized values and are interpretable as relative trajectories within each modality, not absolute cross-modality differences. Pseudotime is an inferred ordering rather than observed elapsed time. Binned cell-level standard errors are descriptive and must not be read as biological-replicate uncertainty.
- Clonotype overlap is conditional on the provided clone definitions, sampling depth and sample identity. Exact spatial matching avoids silently assigning expression to the wrong spots.
- Raw P values and FDR are both retained where computed; exploratory nominal significance is not confirmatory evidence.

## Scope and provenance

This project contains portable implementations of transferable methods from prior single-cell analysis work. Original institution-specific scripts, private paths, donor records, gene-set catalogues, sequence data, and research results are not redistributed. The synthetic example uses arbitrary feature and sample names. Additional ligand–target analysis and read-processing workflows require independent data and resource validation before they can be added as reproducible examples.
