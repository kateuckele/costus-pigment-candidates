#!/bin/bash
#SBATCH --partition=128x24
#SBATCH --job-name=call_vars_trio
#SBATCH --output=logs/call_wgs_variants_pigment_trio_%x_%j.out
#SBATCH --error=logs/call_wgs_variants_pigment_trio_%x_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00

set -euo pipefail

module load bcftools

REPO="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
export BASE="${BASE:-$REPO}"
export BED_SET="${BED_SET:?BED_SET must be set by submit script}"
export MIN_DEPTH="${MIN_DEPTH:-5}"
export THREADS="${SLURM_CPUS_PER_TASK}"
export BAMS_DIR="${BAMS_DIR:-/hb/scratch/kuckele/candidate_color_loci/bams}"

bash "${REPO}/scripts/hpc/call_wgs_variants_pigment_trio.sh"
