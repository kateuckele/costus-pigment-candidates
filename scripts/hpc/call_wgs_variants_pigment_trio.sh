#!/usr/bin/env bash
set -euo pipefail

# Joint variant calling for pigment trio on lasius candidate-gene BED:
#   SRR18516535  C. lasius
#   SRR18516557  C. bracteatus
#   SRR18516550  C. villosissimus
#
# From repo root:
#   BED_SET=candidate_genes_lasius bash scripts/hpc/call_wgs_variants_pigment_trio.sh

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=common.sh
source "${SCRIPT_DIR}/../common.sh"

export INCLUDE_SAMPLES="${INCLUDE_SAMPLES:-SRR18516535,SRR18516557,SRR18516550}"
export EXCLUDE_SAMPLES="${EXCLUDE_SAMPLES:-}"
export BED_SET="${BED_SET:-candidate_genes_lasius}"
export MIN_DEPTH="${MIN_DEPTH:-5}"
export MIN_GQ="${MIN_GQ:-20}"
export MIN_ALT_AD="${MIN_ALT_AD:-2}"
export MAX_DEPTH="${MAX_DEPTH:-200}"
export THREADS="${THREADS:-8}"

echo "Pigment trio variant calling" >&2
echo "  BASE=${BASE}" >&2
echo "  INCLUDE_SAMPLES=${INCLUDE_SAMPLES}" >&2
echo "  VARIANTS_ROOT=${VARIANTS_ROOT}" >&2
echo "  BED_SET=${BED_SET}" >&2
echo "  BAMS_DIR=${BAMS_DIR}" >&2

exec bash "${SCRIPT_DIR}/call_wgs_variants.sh"
