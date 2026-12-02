#!/usr/bin/env bash
#SBATCH --job-name=omics-demo
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=omics-demo-%j.log
set -euo pipefail
# Submit from the repository root after preparing a Python environment.
# Cluster-specific account, partition and module settings are intentionally omitted.
cd "${SLURM_SUBMIT_DIR:?Submit from repository root}"
python -m unittest discover -s tests
python -m examples.run_demo --out "results/demo-${SLURM_JOB_ID}"
