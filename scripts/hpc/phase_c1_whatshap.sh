#!/usr/bin/env bash
set -euo pipefail

# Phase variants at lasius C1 tandem copies (g18066 copy 1 + g18067 copy 2).
#
# For the csq pipeline, use phase_lasius_whatshap.sh or run_phase_csq_pigment_trio.sh
# on the full trio filtered VCF instead.
#
# Cluster:
#   bash scripts/hpc/phase_c1_whatshap.sh
#
# Vill only:
#   SAMPLE=SRR18516550 bash scripts/hpc/phase_c1_whatshap.sh
#
# Requires: whatshap (pip install --user whatshap), bcftools, samtools

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=common.sh
source "${SCRIPT_DIR}/../common.sh"

REF="${LASIUS_REF}"
VCF_DIR="${VCF_DIR:-${VARIANTS_ROOT}/candidate_genes_lasius}"
INPUT_VCF="${INPUT_VCF:-${VCF_DIR}/candidate_genes_lasius.filtered.vcf.gz}"
# Default spans both tandem C1 copies (GFF: g18066 + g18067). Override with REGION=
# or use REGIONS= for comma-separated per-copy intervals.
REGION="${REGION:-Chrom6:3916602-3943932}"
REGIONS="${REGIONS:-Chrom6:3916602-3919212,Chrom6:3941292-3943932}"
OUTDIR="${OUTDIR:-${VCF_DIR}/whatshap}"
SAMPLE="${SAMPLE:-}"  # empty = all samples in VCF with matching BAMs

WHATSHAP="${WHATSHAP:-${HOME}/.local/bin/whatshap}"
if [[ ! -x "$WHATSHAP" ]]; then
  WHATSHAP="$(command -v whatshap || true)"
fi

declare -A BAMS=(
  [SRR18516535]="${BAMS_DIR}/SRR18516535/SRR18516535.lasius_genome.sorted.markdup.bam"
  [SRR18516557]="${BAMS_DIR}/SRR18516557/SRR18516557.lasius_genome.sorted.markdup.bam"
  [SRR18516550]="${BAMS_DIR}/SRR18516550/SRR18516550.lasius_genome.sorted.markdup.bam"
)

for exe in bcftools samtools; do
  command -v "$exe" >/dev/null 2>&1 || { echo "$exe is required." >&2; exit 1; }
done
[[ -x "$WHATSHAP" ]] || {
  echo "whatshap not found. Install with: pip install --user whatshap" >&2
  exit 1
}
[[ -f "$INPUT_VCF" ]] || { echo "Missing VCF: $INPUT_VCF" >&2; exit 1; }
[[ -f "$REF" ]] || { echo "Missing reference: $REF" >&2; exit 1; }

mkdir -p "$OUTDIR"

if [[ -n "$SAMPLE" ]]; then
  SAMPLES=("$SAMPLE")
else
  mapfile -t SAMPLES < <(bcftools query -l "$INPUT_VCF")
fi

BAM_ARGS=()
for s in "${SAMPLES[@]}"; do
  bam="${BAMS[$s]:-}"
  [[ -n "$bam" && -f "$bam" ]] || { echo "Missing BAM for sample ${s}" >&2; exit 1; }
  [[ -f "${bam}.bai" ]] || samtools index "$bam"
  BAM_ARGS+=("$bam")
done

LABEL="$(IFS=_; echo "${SAMPLES[*]}")"
PHASED_VCF="${OUTDIR}/C1_${LABEL}.phased.vcf.gz"
REPORT="${OUTDIR}/C1_${LABEL}.phased.report.txt"

echo "WhatsHap C1 phasing (lasius copy 1 + copy 2)" >&2
echo "  INPUT_VCF=${INPUT_VCF}" >&2
echo "  REGION=${REGION}" >&2
echo "  REGIONS=${REGIONS}" >&2
echo "  SAMPLES=${SAMPLES[*]}" >&2
echo "  OUT=${PHASED_VCF}" >&2

# Subset to C1 tandem span (or per-copy REGIONS) for speed and relevant phasing blocks.
REGION_VCF="${OUTDIR}/C1_input.subset.vcf.gz"
bcftools view -r "$REGION" -Oz -o "$REGION_VCF" "$INPUT_VCF"
bcftools index -t "$REGION_VCF"

PHASE_CMD=(
  "$WHATSHAP" phase
  -o "$PHASED_VCF"
  --reference "$REF"
  --tag PS
)
if [[ ${#SAMPLES[@]} -eq 1 ]]; then
  PHASE_CMD+=(--ignore-read-groups --sample "${SAMPLES[0]}")
fi
PHASE_CMD+=("$REGION_VCF")
for bam in "${BAM_ARGS[@]}"; do
  PHASE_CMD+=("$bam")
done

"${PHASE_CMD[@]}" 2>&1 | tee "$REPORT"

bcftools index -t "$PHASED_VCF"

"$WHATSHAP" stats "$PHASED_VCF" > "${OUTDIR}/C1_${LABEL}.phased.stats.txt" 2>&1 || true

echo "" >&2
echo "Phased VCF: ${PHASED_VCF}" >&2
echo "Report:     ${REPORT}" >&2
echo "Stats:      ${OUTDIR}/C1_${LABEL}.phased.stats.txt" >&2
echo "" >&2
echo "Het genotypes (pipe = phased):" >&2
bcftools query -r "$REGION" -f '[%CHROM:%POS %SAMPLE=%GT\n]' "$PHASED_VCF" \
  | awk '$2 ~ /0\|1|1\|0/' | head -30
