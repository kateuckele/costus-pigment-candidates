#!/usr/bin/env bash
set -euo pipefail

# Rename VCF contigs and annotate with bcftools csq (pigment-trio layout).
#
# Usage:
#   source scripts/common.sh  # optional; or set BASE to repo root
#   BED_SET=candidate_genes_lasius bash scripts/hpc/run_bcftools_csq.sh

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=common.sh
source "${SCRIPT_DIR}/../common.sh"

BED_SET="${BED_SET:-candidate_genes_lasius}"
CSQ_BUNDLE="${CSQ_BUNDLE:-${BASE}/data/reference/csq}"
CSQ_GFF="${CSQ_GFF:-${CSQ_BUNDLE}/candidate_genes.csq.gff3}"
RENAME_MAP="${RENAME_MAP:-${CSQ_BUNDLE}/contig_rename_map.tsv}"
CSQ_FASTA="${CSQ_FASTA:-${CSQ_BUNDLE}/C.lasius_genome_NCBI.csq.fasta}"
THREADS="${THREADS:-1}"
VARIANTS_ROOT="${VARIANTS_ROOT:-${BASE}/results/variants_pigment_trio}"

VARDIR="${VARDIR:-${VARIANTS_ROOT}/${BED_SET}}"
INPUT_VCF="${INPUT_VCF:-${VARDIR}/${BED_SET}.filtered.vcf.gz}"
LC_VCF="${LC_VCF:-${VARDIR}/${BED_SET}.lc.vcf.gz}"
CSQ_VCF="${CSQ_VCF:-${VARDIR}/${BED_SET}.csq.vcf.gz}"
CSQ_LOG="${CSQ_LOG:-${VARDIR}/bcftools_csq.log}"
SUMMARY_TSV="${SUMMARY_TSV:-${VARDIR}/csq_consequence_summary.tsv}"

for exe in bcftools; do
  command -v "$exe" >/dev/null 2>&1 || { echo "$exe is required." >&2; exit 1; }
done

for path in "$INPUT_VCF" "$CSQ_GFF" "$RENAME_MAP" "$CSQ_FASTA"; do
  [[ -f "$path" ]] || { echo "Missing required input: $path" >&2; exit 1; }
done
[[ -f "${CSQ_FASTA}.fai" ]] || { echo "Missing FASTA index: ${CSQ_FASTA}.fai (run fix_gff_for_csq.sh --write-fasta)" >&2; exit 1; }

mkdir -p "$VARDIR"

echo "Input VCF:    $INPUT_VCF"
echo "CSQ GFF:      $CSQ_GFF"
echo "CSQ FASTA:    $CSQ_FASTA"
echo "Output CSQ:   $CSQ_VCF"

if [[ -f "$LC_VCF" ]]; then
  echo "Reusing existing lowercase VCF: $LC_VCF"
else
  echo "Renaming VCF contigs to lowercase..."
  bcftools annotate --threads "$THREADS" --rename-chrs "$RENAME_MAP" "$INPUT_VCF" -Oz -o "$LC_VCF"
  bcftools index --threads "$THREADS" -t "$LC_VCF"
fi

echo "Running bcftools csq..."
bcftools csq --threads "$THREADS" -p a -f "$CSQ_FASTA" -g "$CSQ_GFF" -Oz -o "$CSQ_VCF" "$LC_VCF" 2> "$CSQ_LOG"
bcftools index --threads "$THREADS" -t "$CSQ_VCF"

n_sites="$(bcftools view -H "$CSQ_VCF" | wc -l | tr -d ' ')"
echo "Annotated $n_sites variant sites."

{
  echo -e "consequence\tcount"
  bcftools query -f '%INFO/BCSQ\n' "$CSQ_VCF" \
    | awk -F'|' 'NF {print $1}' \
    | sort \
    | uniq -c \
    | awk '{print $2 "\t" $1}' \
    | sort -t$'\t' -k2,2nr
} > "$SUMMARY_TSV"

echo "Wrote $CSQ_VCF"
echo "Wrote $SUMMARY_TSV"
