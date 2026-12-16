#!/usr/bin/env bash
set -euo pipefail

# Annotate pigment-trio VCF with bcftools csq.
# For lasius WhatsHap phasing first: bash scripts/hpc/run_phase_csq_pigment_trio.sh

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=common.sh
source "${SCRIPT_DIR}/../common.sh"

export BED_SET="${BED_SET:-candidate_genes_lasius}"

VARDIR="${VARIANTS_ROOT}/${BED_SET}"
export INPUT_VCF="${INPUT_VCF:-${VARDIR}/${BED_SET}.filtered.vcf.gz}"
export LC_VCF="${LC_VCF:-${VARDIR}/${BED_SET}.lc.vcf.gz}"
export CSQ_VCF="${CSQ_VCF:-${VARDIR}/${BED_SET}.csq.vcf.gz}"

echo "Pigment trio bcftools csq" >&2
echo "  INPUT_VCF=${INPUT_VCF}" >&2
echo "  CSQ_VCF=${CSQ_VCF}" >&2

exec bash "${SCRIPT_DIR}/run_bcftools_csq.sh"
