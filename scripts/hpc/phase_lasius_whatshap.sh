#!/usr/bin/env bash
set -euo pipefail

# Phase lasius genotypes in the pigment-trio filtered VCF with WhatsHap.
# Output is a full multi-sample VCF (lasius GTs phased where reads connect
# variants; brac and vill unchanged). Feed directly to run_bcftools_csq_pigment_trio.sh.
#
# Cluster:
#   bash scripts/hpc/phase_lasius_whatshap.sh
#   bash scripts/hpc/run_phase_csq_pigment_trio.sh   # phase + csq
#
# Requires: whatshap (pip install --user whatshap), bcftools, samtools

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=common.sh
source "${SCRIPT_DIR}/../common.sh"

REF="${LASIUS_REF}"
VCF_DIR="${VCF_DIR:-${VARIANTS_ROOT}/candidate_genes_lasius}"
BED_SET="${BED_SET:-candidate_genes_lasius}"
INPUT_VCF="${INPUT_VCF:-${VCF_DIR}/${BED_SET}.filtered.vcf.gz}"
LASIUS_SAMPLE="${LASIUS_SAMPLE:-SRR18516535}"
LASIUS_BAM="${LASIUS_BAM:-${BAMS_DIR}/${LASIUS_SAMPLE}/${LASIUS_SAMPLE}.lasius_genome.sorted.markdup.bam}"
OUTDIR="${OUTDIR:-${VCF_DIR}}"
PHASED_VCF="${PHASED_VCF:-${OUTDIR}/${BED_SET}.lasius_phased.vcf.gz}"
REPORT="${REPORT:-${OUTDIR}/${BED_SET}.lasius_phased.report.txt}"

WHATSHAP="${WHATSHAP:-${HOME}/.local/bin/whatshap}"
if [[ ! -x "$WHATSHAP" ]]; then
  WHATSHAP="$(command -v whatshap || true)"
fi

for exe in bcftools samtools; do
  command -v "$exe" >/dev/null 2>&1 || { echo "$exe is required." >&2; exit 1; }
done
[[ -x "$WHATSHAP" ]] || {
  echo "whatshap not found. Install with: pip install --user whatshap" >&2
  exit 1
}
[[ -f "$INPUT_VCF" ]] || { echo "Missing VCF: $INPUT_VCF" >&2; exit 1; }
[[ -f "$REF" ]] || { echo "Missing reference: $REF" >&2; exit 1; }
[[ -f "$LASIUS_BAM" ]] || { echo "Missing BAM: $LASIUS_BAM" >&2; exit 1; }
[[ -f "${LASIUS_BAM}.bai" ]] || samtools index "$LASIUS_BAM"

mkdir -p "$OUTDIR"

echo "WhatsHap lasius phasing (full trio VCF)" >&2
echo "  INPUT_VCF=${INPUT_VCF}" >&2
echo "  LASIUS_SAMPLE=${LASIUS_SAMPLE}" >&2
echo "  LASIUS_BAM=${LASIUS_BAM}" >&2
echo "  OUT=${PHASED_VCF}" >&2

"$WHATSHAP" phase \
  -o "$PHASED_VCF" \
  --reference "$REF" \
  --ignore-read-groups \
  --sample "$LASIUS_SAMPLE" \
  --tag PS \
  "$INPUT_VCF" \
  "$LASIUS_BAM" \
  2>&1 | tee "$REPORT"

bcftools index -t "$PHASED_VCF"

n_phased="$(bcftools query -s "$LASIUS_SAMPLE" -f '[%GT\n]' "$PHASED_VCF" | awk '$1 ~ /\|/' | wc -l | tr -d ' ')"
echo "" >&2
echo "Phased VCF: ${PHASED_VCF}" >&2
echo "Report:     ${REPORT}" >&2
echo "Lasius phased het sites: ${n_phased}" >&2
