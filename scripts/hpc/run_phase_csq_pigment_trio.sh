#!/usr/bin/env bash
set -euo pipefail

# Phase lasius GTs with WhatsHap, then bcftools csq on the phased trio VCF.
#
#   bash scripts/hpc/run_phase_csq_pigment_trio.sh
#   SKIP_PHASE=1 bash scripts/hpc/run_phase_csq_pigment_trio.sh

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=common.sh
source "${SCRIPT_DIR}/../common.sh"

export BED_SET="${BED_SET:-candidate_genes_lasius}"

VARDIR="${VARIANTS_ROOT}/${BED_SET}"
PHASED_VCF="${PHASED_VCF:-${VARDIR}/${BED_SET}.lasius_phased.vcf.gz}"

if [[ "${SKIP_PHASE:-0}" != "1" ]]; then
  bash "${SCRIPT_DIR}/phase_lasius_whatshap.sh"
fi

[[ -f "$PHASED_VCF" ]] || { echo "Missing phased VCF: $PHASED_VCF" >&2; exit 1; }

export INPUT_VCF="$PHASED_VCF"
export LC_VCF="${LC_VCF:-${VARDIR}/${BED_SET}.lasius_phased.lc.vcf.gz}"
export CSQ_VCF="${CSQ_VCF:-${VARDIR}/${BED_SET}.csq.vcf.gz}"

bash "${SCRIPT_DIR}/run_bcftools_csq_pigment_trio.sh"
