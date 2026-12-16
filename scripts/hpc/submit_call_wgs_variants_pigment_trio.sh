#!/usr/bin/env bash
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
SLURM_SCRIPT="${SLURM_SCRIPT:-${REPO}/scripts/hpc/call_wgs_variants_pigment_trio.slurm}"

export MIN_DEPTH="${MIN_DEPTH:-5}"
export MIN_GQ="${MIN_GQ:-20}"
export MIN_ALT_AD="${MIN_ALT_AD:-2}"
export MAX_DEPTH="${MAX_DEPTH:-200}"
export EXCLUDE_SAMPLES=""

# Markdup BAMs on Hummingbird scratch (override if your layout differs)
export BAMS_DIR="${BAMS_DIR:-/hb/scratch/kuckele/candidate_color_loci/bams}"

GENES_JOB="$(sbatch --parsable \
  --job-name=call_vars_trio_genes \
  --cpus-per-task=8 \
  --mem=32G \
  --time=04:00:00 \
  --chdir="${REPO}" \
  --export=ALL,BASE="${REPO}",BED_SET=candidate_genes_lasius,MIN_DEPTH="${MIN_DEPTH}",BAMS_DIR="${BAMS_DIR}" \
  "${SLURM_SCRIPT}")"

echo "Submitted pigment-trio variant calling: ${GENES_JOB}"
echo "  repo:    ${REPO}"
echo "  BAMS_DIR:${BAMS_DIR}"
echo "  samples: SRR18516535 (lasius), SRR18516557 (brac), SRR18516550 (vill)"
echo "  output:  ${REPO}/results/variants_pigment_trio/candidate_genes_lasius/"
