#!/usr/bin/env bash
set -euo pipefail

# Prepare Lasius GFF (and optional FASTA) for bcftools csq in this repo.
#
# Usage (from repo root):
#   bash scripts/hpc/fix_gff_for_csq.sh --base . --write-fasta
#
# Outputs under data/reference/csq/:
#   candidate_genes.csq.gff3
#   contig_rename_map.tsv
#   C.lasius_genome_NCBI.csq.fasta   (--write-fasta)

usage() {
  sed -n '2,12p' "$0" | sed 's/^# \{0,1\}//'
  exit "${1:-0}"
}

BASE="${BASE:-.}"
GFF=""
OUTDIR=""
MODE="candidate_genes"
LOCI=""
FASTA=""
WRITE_FASTA=0
BIOTYPE="protein_coding"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --base) BASE="$2"; shift 2 ;;
    --gff) GFF="$2"; shift 2 ;;
    --outdir) OUTDIR="$2"; shift 2 ;;
    --mode) MODE="$2"; shift 2 ;;
    --loci) LOCI="$2"; shift 2 ;;
    --fasta) FASTA="$2"; shift 2 ;;
    --write-fasta) WRITE_FASTA=1; shift ;;
    --biotype) BIOTYPE="$2"; shift 2 ;;
    -h|--help) usage 0 ;;
    *) echo "Unknown argument: $1" >&2; usage 1 ;;
  esac
done

case "$MODE" in
  candidate_genes|full) ;;
  *) echo "MODE must be candidate_genes or full (got: $MODE)" >&2; exit 1 ;;
esac

GFF="${GFF:-$BASE/data/annotations/Lasius_annotation.renamed.gff3}"
FASTA="${FASTA:-$BASE/data/genomes/C.lasius_genome_NCBI.fasta}"
LOCI="${LOCI:-$BASE/config/candidate_loci.tsv}"
OUTDIR="${OUTDIR:-$BASE/data/reference/csq}"

for path in "$GFF"; do
  [[ -f "$path" ]] || { echo "Missing GFF: $path" >&2; exit 1; }
done
if [[ "$MODE" == candidate_genes ]]; then
  [[ -f "$LOCI" ]] || { echo "Missing loci table: $LOCI" >&2; exit 1; }
fi
if [[ "$WRITE_FASTA" -eq 1 ]]; then
  [[ -f "$FASTA" ]] || { echo "Missing FASTA: $FASTA" >&2; exit 1; }
  command -v samtools >/dev/null 2>&1 || { echo "samtools is required for --write-fasta." >&2; exit 1; }
fi

mkdir -p "$OUTDIR"

if [[ "$MODE" == candidate_genes ]]; then
  out_gff="$OUTDIR/candidate_genes.csq.gff3"
  gene_ids="$OUTDIR/candidate_gene_ids.txt"
  awk -F'\t' 'NR == 1 {next} $1 ~ /^lasius_/ {print $10}' "$LOCI" | sort -u > "$gene_ids"
  n_genes="$(wc -l < "$gene_ids" | tr -d ' ')"
  [[ "$n_genes" -gt 0 ]] || { echo "No lasius gene IDs in $LOCI" >&2; exit 1; }

  filter_gff="$OUTDIR/.candidate_gff_filter.awk"
  cat > "$filter_gff" <<'AWK'
BEGIN { FS = OFS = "\t" }
FNR == NR {
  gsub(/\r$/, "", $0)
  keep_gene[$0] = 1
  next
}
/^#/ { print; next }
!($0 ~ /\t/) { next }
{
  attrs = $9
  id = ""; parent = ""; gene_id = ""
  n = split(attrs, parts, ";")
  for (i = 1; i <= n; i++) {
    if (parts[i] ~ /^ID=/) id = substr(parts[i], 4)
    if (parts[i] ~ /^Parent=/) parent = substr(parts[i], 8)
    if (parts[i] ~ /^gene_id=/) gene_id = substr(parts[i], 9)
  }
  tx = id
  sub(/\.t[0-9]+$/, "", tx)
  g = gene_id
  if (g == "") g = tx
  if (g == "") g = parent
  sub(/\.t[0-9]+$/, "", g)
  if (keep_gene[g] || keep_gene[id] || keep_gene[parent] || keep_gene[tx]) print
}
AWK

  awk -f "$filter_gff" "$gene_ids" "$GFF" > "$OUTDIR/.candidate_genes.raw.gff3"
  rm -f "$filter_gff"
  src_gff="$OUTDIR/.candidate_genes.raw.gff3"
else
  out_gff="$OUTDIR/Lasius_annotation.csq.gff3"
  src_gff="$GFF"
fi

fix_gff="$OUTDIR/.fix_gff.awk"
cat > "$fix_gff" <<AWK
BEGIN { FS = OFS = "\t"; biotype = "$BIOTYPE" }
/^#/ { print; next }
!(\$0 ~ /\t/) { next }
{
  \$1 = tolower(\$1)
  if (\$3 == "transcript" && \$9 !~ /biotype=/) {
    \$9 = \$9 ";" "biotype=" biotype
  }
  print
}
AWK

awk -f "$fix_gff" "$src_gff" > "$out_gff"
rm -f "$fix_gff"
[[ "$MODE" == "candidate_genes" ]] && rm -f "$OUTDIR/.candidate_genes.raw.gff3"

rename_map="$OUTDIR/contig_rename_map.tsv"
if [[ -f "${FASTA}.fai" ]]; then
  awk -F'\t' '{
    lc = tolower($1)
    if (lc != $1) print $1 "\t" lc
  }' "${FASTA}.fai" | sort -u > "$rename_map"
else
  awk -F'\t' '{
    if ($0 !~ /^#/) {
      lc = tolower($1)
      if (lc != $1) print $1 "\t" lc
    }
  }' "$out_gff" | sort -u > "$rename_map"
fi

if [[ "$WRITE_FASTA" -eq 1 ]]; then
  csq_fasta="$OUTDIR/$(basename "$FASTA" .fasta).csq.fasta"
  awk '
    /^>/ {
      name = substr($0, 2)
      sub(/:.*/, "", name)
      print ">" tolower(name)
      next
    }
    { print }
  ' "$FASTA" > "$csq_fasta"
  samtools faidx "$csq_fasta"
  echo "Wrote $csq_fasta"
fi

echo "Wrote csq bundle to $OUTDIR"
