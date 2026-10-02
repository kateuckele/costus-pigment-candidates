#!/usr/bin/env bash
set -euo pipefail

# Call variants and build per-sample consensus FASTAs for lasius-reference WGS BAMs.
#
# Cluster usage (one target set):
#   BED_SET=qtl_interval bash scripts/hpc/call_wgs_variants.sh
#
# Cluster usage (all three target sets):
#   RUN_ALL_BED_SETS=1 bash scripts/hpc/call_wgs_variants.sh
#
# Rebuild per-sample filtered VCFs and consensus from existing joint VCFs (no mpileup):
#   CONSENSUS_ONLY=1 BED_SET=candidate_genes_lasius bash scripts/hpc/call_wgs_variants.sh
#   CONSENSUS_ONLY=1 RUN_ALL_BED_SETS=1 bash scripts/hpc/call_wgs_variants.sh
#
# Local/project usage:
#   BED_SET=candidate_genes_lasius bash scripts/hpc/call_wgs_variants.sh config/samples_pigment_trio.tsv
#
# Target sets (all use MIN_DEPTH=5 by default):
#   qtl_interval
#   candidate_genes_lasius
#   candidate_genes_lasius_plus_10000bp
#
# Markdup BAMs are required. Samples without a valid
# *.lasius_genome.sorted.markdup.bam (>1 MB, indexed, quickcheck) are skipped.
# INCLUDE_SAMPLES (comma-separated) restricts mpileup to listed sample IDs; when unset,
# all non-excluded WGS samples from sra_ids.txt or samples.tsv are used.
# EXCLUDE_SAMPLES (comma-separated) drops samples before mpileup (default: shallow-QC failures).
# bcftools mpileup skips secondary/duplicate/filtered reads via --skip-any-set (EXCLUDE_FLAGS).
#
# Filtering strategy:
#   Joint (light):  QUAL >= MIN_QUAL_JOINT (default 10). Keeps a broad site panel for
#                   multi-sample VCF; does not apply per-sample depth rules.
#   Per-sample (strong, before consensus): FORMAT/DP >= MIN_DEPTH, FORMAT/GQ >= MIN_GQ,
#                   and alt-support FORMAT/AD[1] >= MIN_ALT_AD for non-ref genotypes.
#                   MAX_DEPTH (default 200) caps extreme pileups. Site QUAL is joint-only.
#   Consensus:      per-region bcftools consensus with -m mask BED (depth + filter-fail
#                   sites to N; skips overlapping variants, ref coords stay valid).
#
# Other filters already handled upstream:
#   - Read-level: EXCLUDE_FLAGS (UNMAP,SECONDARY,QCFAIL,DUP) in mpileup (--skip-any-set)
#   - Call-level: bcftools call -mv -a GQ emits FORMAT/GQ at variant sites

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=common.sh
source "${SCRIPT_DIR}/../common.sh"

if [[ "${PIGMENT_REPO_LAYOUT:-}" == 1 ]]; then
  ref="${LASIUS_REF}"
  targets_dir="${TARGETS_DIR}"
  samples_tsv="${1:-${SAMPLES_TSV}}"
  sra_list="${SRA_LIST}"
  variants_root="${VARIANTS_ROOT}"
else
  BASE="${BASE:-.}"
  ref="${LASIUS_REF:-data/genomes/C.lasius_genome_NCBI.fasta}"
  targets_dir="${TARGETS_DIR:-results/targets}"
  samples_tsv="${1:-${SAMPLES_TSV:-config/samples_pigment_trio.tsv}}"
  sra_list="${SRA_LIST:-config/sra_pigment_trio.txt}"
  variants_root="${VARIANTS_ROOT:-results/variants_pigment_trio}"
  BAMS_DIR="${BAMS_DIR:-}"
fi

if [[ -z "${BAMS_DIR}" ]]; then
  echo "BAMS_DIR is required (BAM tree is not stored in this repo)." >&2
  echo "Example: BAMS_DIR=/hb/scratch/kuckele/candidate_color_loci/bams" >&2
  exit 1
fi

threads="${THREADS:-8}"
min_qual_joint="${MIN_QUAL_JOINT:-10}"
min_gq="${MIN_GQ:-20}"
min_alt_ad="${MIN_ALT_AD:-2}"
max_depth="${MAX_DEPTH:-200}"
include_samples="${INCLUDE_SAMPLES:-}"
exclude_samples="${EXCLUDE_SAMPLES:-}"
exclude_flags="${EXCLUDE_FLAGS:-UNMAP,SECONDARY,QCFAIL,DUP}"
bed_set="${BED_SET:-candidate_genes_lasius_plus_10000bp}"
run_all="${RUN_ALL_BED_SETS:-0}"
consensus_only="${CONSENSUS_ONLY:-0}"

for exe in samtools bcftools bedtools; do
  command -v "$exe" >/dev/null 2>&1 || { echo "$exe is required." >&2; exit 1; }
done

[[ -f "$ref" ]] || { echo "Missing reference: $ref" >&2; exit 1; }
[[ -f "${ref}.fai" ]] || samtools faidx "$ref"

default_min_depth() {
  echo 5
}

build_depth_fail_bed() {
  local bam="$1"
  local targets_bed="$2"
  local min_depth="$3"
  local bed_out="$4"
  samtools depth -a -b "$targets_bed" "$bam" | awk -v min="$min_depth" -v max="$max_depth" '
    {
      depth = $3 + 0
      if (depth < min || (max != "" && depth > max)) {
        print $1 "\t" ($2 - 1) "\t" $2
      }
    }
  ' > "$bed_out"
}

build_vcf_fail_bed() {
  local joint_vcf="$1"
  local fail_expr="$2"
  local bed_out="$3"
  # joint_vcf is already single-sample (bcftools view -s); do not pass -s again.
  bcftools filter -i "$fail_expr" -Ou "$joint_vcf" \
    | bcftools query -f '%CHROM\t%POS0\t%END\n' > "$bed_out"
}

merge_mask_beds() {
  local depth_bed="$1"
  local vcf_bed="$2"
  local merged_bed="$3"
  : > "$merged_bed"
  if [[ -s "$depth_bed" ]]; then
    cat "$depth_bed" >> "$merged_bed"
  fi
  if [[ -s "$vcf_bed" ]]; then
    cat "$vcf_bed" >> "$merged_bed"
  fi
  if [[ ! -s "$merged_bed" ]]; then
    return 0
  fi
  sort -k1,1 -k2,2n "$merged_bed" | bedtools merge > "${merged_bed}.tmp"
  mv "${merged_bed}.tmp" "$merged_bed"
}

region_mask_bed() {
  local chrom="$1"
  local start="$2"
  local end="$3"
  local depth_bed="$4"
  local vcf_bed="$5"
  local out_bed="$6"
  : > "$out_bed"
  for src in "$depth_bed" "$vcf_bed"; do
    [[ -s "$src" ]] || continue
    # bcftools consensus --mask expects absolute genome coordinates (chrom start end).
    awk -v c="$chrom" -v s="$start" -v e="$end" '
      $1 == c && $2 < e && $3 > s {
        lo = ($2 < s ? s : $2)
        hi = ($3 > e ? e : $3)
        if (lo < hi) {
          print c "\t" lo "\t" hi
        }
      }
    ' "$src" >> "$out_bed"
  done
  if [[ -s "$out_bed" ]]; then
    sort -k1,1 -k2,2n "$out_bed" | bedtools merge > "${out_bed}.tmp"
    mv "${out_bed}.tmp" "$out_bed"
  fi
}

build_region_consensus() {
  local pass_vcf="$1"
  local ref="$2"
  local targets_bed="$3"
  local depth_fail_bed="$4"
  local vcf_fail_bed="$5"
  local out_fa="$6"
  local tmp_dir="$7"
  mkdir -p "$tmp_dir"
  : > "$out_fa"
  while read -r chrom start end _rest; do
    [[ -n "$chrom" ]] || continue
    local start_1=$((start + 1))
    local region_name="${chrom}:${start_1}-${end}"
    local region_ref="$tmp_dir/region.ref.fa"
    local region_mask="$tmp_dir/region.mask.bed"
    local region_out="$tmp_dir/region.out.fa"

    samtools faidx "$ref" "$region_name" > "$region_ref"
    region_mask_bed "$chrom" "$start" "$end" "$depth_fail_bed" "$vcf_fail_bed" "$region_mask"
    if [[ -s "$region_mask" ]]; then
      bcftools consensus \
        --iupac-codes \
        --fasta-ref "$region_ref" \
        --mask "$region_mask" \
        --mask-with N \
        "$pass_vcf" > "$region_out" || {
          echo "bcftools consensus failed for ${region_name} (sample VCF: ${pass_vcf})." >&2
          return 1
        }
    else
      bcftools consensus \
        --iupac-codes \
        --fasta-ref "$region_ref" \
        "$pass_vcf" > "$region_out" || {
          echo "bcftools consensus failed for ${region_name} (sample VCF: ${pass_vcf})." >&2
          return 1
        }
    fi
    cat "$region_out" >> "$out_fa"
  done < "$targets_bed"
}

resolve_targets_bed() {
  local label="$1"
  local bed="${TARGETS_BED:-}"
  if [[ -n "$bed" ]]; then
    echo "$bed"
    return 0
  fi
  if [[ -f "${targets_dir}/${label}.bed" ]]; then
    echo "${targets_dir}/${label}.bed"
    return 0
  fi
  echo "Missing targets BED for ${label} under ${targets_dir}" >&2
  return 1
}

sample_from_bam() {
  local bam="$1"
  basename "${bam%.lasius_genome.sorted.markdup.bam}"
}

bam_size_bytes() {
  local bam="$1"
  if stat -c%s "$bam" >/dev/null 2>&1; then
    stat -c%s "$bam"
  else
    stat -f%z "$bam"
  fi
}

valid_markdup_bam() {
  local bam="$1"
  [[ -s "$bam" && -f "${bam}.bai" ]] || return 1
  [[ "$(bam_size_bytes "$bam")" -gt 1000000 ]] || return 1
  samtools quickcheck -v "$bam" >/dev/null 2>&1
}

is_excluded_sample() {
  local sample_id="$1"
  [[ -n "$exclude_samples" ]] || return 1
  [[ ",${exclude_samples}," == *",${sample_id},"* ]]
}

is_included_sample() {
  local sample_id="$1"
  [[ -n "$include_samples" ]] || return 0
  [[ ",${include_samples}," == *",${sample_id},"* ]]
}

select_lasius_bam() {
  local sample_id="$1"
  local markdup_bam
  local bams_root="${BAMS_DIR}"
  markdup_bam="${bams_root}/${sample_id}/${sample_id}.lasius_genome.sorted.markdup.bam"

  if valid_markdup_bam "$markdup_bam"; then
    echo "$markdup_bam"
  else
    echo ""
  fi
}

markdup_skip_reason() {
  local sample_id="$1"
  local markdup_bam
  local bams_root="${BAMS_DIR}"
  markdup_bam="${bams_root}/${sample_id}/${sample_id}.lasius_genome.sorted.markdup.bam"

  if [[ ! -s "$markdup_bam" ]]; then
    echo "missing markdup BAM (*.lasius_genome.sorted.markdup.bam)"
  elif [[ ! -f "${markdup_bam}.bai" ]]; then
    echo "markdup BAM missing index (.bai)"
  elif [[ "$(bam_size_bytes "$markdup_bam")" -le 1000000 ]]; then
    echo "markdup BAM too small (<1 MB; likely truncated)"
  elif ! samtools quickcheck -v "$markdup_bam" >/dev/null 2>&1; then
    echo "markdup BAM failed samtools quickcheck"
  else
    echo "markdup BAM failed validation"
  fi
}

per_sample_fail_expr() {
  local min_depth="$1"
  local expr="FORMAT/DP < ${min_depth} || GT = \"./.\" || GQ < ${min_gq} || (GT != \"RR\" && GT != \"./.\" && AD[0:1] < ${min_alt_ad})"
  if [[ -n "$max_depth" ]]; then
    expr="${expr} || FORMAT/DP > ${max_depth}"
  fi
  printf '%s' "$expr"
}

per_sample_pass_expr() {
  local min_depth="$1"
  local expr="FORMAT/DP >= ${min_depth} && GT != \"./.\" && GQ >= ${min_gq} && (GT = \"RR\" || AD[0:1] >= ${min_alt_ad})"
  if [[ -n "$max_depth" ]]; then
    expr="${expr} && FORMAT/DP <= ${max_depth}"
  fi
  printf '%s' "$expr"
}

build_bam_list() {
  local out_list="$1"
  : > "$out_list"
  if [[ -f "$sra_list" ]]; then
    while IFS= read -r sample_id; do
      [[ -n "$sample_id" ]] || continue
      if ! is_included_sample "$sample_id"; then
        continue
      fi
      if is_excluded_sample "$sample_id"; then
        echo "Skipping ${sample_id}: listed in EXCLUDE_SAMPLES." >&2
        continue
      fi
      preferred="$(select_lasius_bam "$sample_id")"
      if [[ -n "$preferred" ]]; then
        echo "$preferred" >> "$out_list"
      else
        echo "Skipping ${sample_id}: $(markdup_skip_reason "$sample_id")." >&2
      fi
    done < "$sra_list"
  elif [[ -f "$samples_tsv" ]]; then
    awk -F'\t' 'NR > 1 && $3 == "WGS" {print $1}' "$samples_tsv" | while IFS= read -r sample_id; do
      [[ -n "$sample_id" ]] || continue
      if ! is_included_sample "$sample_id"; then
        continue
      fi
      if is_excluded_sample "$sample_id"; then
        echo "Skipping ${sample_id}: listed in EXCLUDE_SAMPLES." >&2
        continue
      fi
      preferred="$(select_lasius_bam "$sample_id")"
      if [[ -n "$preferred" ]]; then
        echo "$preferred" >> "$out_list"
      else
        echo "Skipping ${sample_id}: $(markdup_skip_reason "$sample_id")." >&2
      fi
    done
  else
    echo "Missing sample list: provide ${sra_list:-sra_ids.txt} or ${samples_tsv}" >&2
    return 1
  fi
}

call_target_set() {
  local label="$1"
  local targets_bed="$2"
  local min_depth="${MIN_DEPTH:-$(default_min_depth "$label")}"
  local outdir="${OUTDIR:-${variants_root}/${label}}"

  mkdir -p "$outdir/consensus"
  echo "Running target set: ${label}" >&2
  echo "  BED: ${targets_bed}" >&2
  echo "  OUT: ${outdir}" >&2
  echo "  MIN_DEPTH: ${min_depth}" >&2
  echo "  MIN_QUAL_JOINT: ${min_qual_joint}" >&2
  echo "  MIN_GQ (per-sample): ${min_gq}" >&2
  echo "  MIN_ALT_AD (per-sample): ${min_alt_ad}" >&2
  echo "  INCLUDE_SAMPLES: ${include_samples:-<all>}" >&2
  echo "  EXCLUDE_SAMPLES: ${exclude_samples:-<none>}" >&2
  echo "  MAX_DEPTH (per-sample): ${max_depth:-<disabled>}" >&2
  echo "  CONSENSUS_ONLY: ${consensus_only}" >&2

  local filtered_bed="${outdir}/${label}.reference_filtered.bed"
  awk 'NR == FNR {refs[$1] = 1; next} ($1 in refs)' "${ref}.fai" "$targets_bed" \
    | sort -k1,1 -k2,2n > "$filtered_bed"
  if [[ ! -s "$filtered_bed" ]]; then
    echo "No intervals in ${targets_bed} match ${ref} contigs." >&2
    return 1
  fi

  local bam_list="${outdir}/wgs_lasius_genome_bams.txt"
  build_bam_list "$bam_list"
  if [[ ! -s "$bam_list" ]]; then
    echo "No WGS BAMs found for ${label}." >&2
    return 1
  fi

  while read -r bam; do
    [[ -f "${bam}.bai" ]] || samtools index "$bam"
  done < "$bam_list"

  local raw_vcf="${outdir}/${label}.raw.vcf.gz"
  local filtered_vcf="${outdir}/${label}.filtered.vcf.gz"

  if [[ "$consensus_only" == "1" ]]; then
    [[ -f "$filtered_vcf" ]] || {
      echo "CONSENSUS_ONLY: missing joint filtered VCF: ${filtered_vcf}" >&2
      return 1
    }
    [[ -f "${filtered_vcf}.tbi" ]] || bcftools index -t "$filtered_vcf"
    echo "CONSENSUS_ONLY: reusing ${filtered_vcf}; skipping mpileup/call." >&2
  else
    bcftools mpileup \
      --threads "$threads" \
      --fasta-ref "$ref" \
      --regions-file "$filtered_bed" \
      --annotate FORMAT/DP,FORMAT/AD \
      --skip-any-set "$exclude_flags" \
      --bam-list "$bam_list" \
      -Ou \
      | bcftools call --threads "$threads" -mv -a GQ -Ou \
      | bcftools sort -Oz -o "$raw_vcf"
    bcftools index -t "$raw_vcf"

    bcftools filter \
      --threads "$threads" \
      -e "QUAL < ${min_qual_joint}" \
      -Oz -o "$filtered_vcf" "$raw_vcf"
    bcftools index -t "$filtered_vcf"

    bcftools stats "$filtered_vcf" > "${outdir}/${label}.filtered.bcftools_stats.txt"
  fi

  local sample_fail_expr sample_pass_expr
  sample_fail_expr="$(per_sample_fail_expr "$min_depth")"
  sample_pass_expr="$(per_sample_pass_expr "$min_depth")"

  while read -r bam; do
    local sample sample_dir sample_joint_vcf sample_pass_vcf
    local consensus depth_fail_bed vcf_fail_bed merged_mask_bed consensus_tmp
    sample="$(sample_from_bam "$bam")"
    sample_dir="${outdir}/consensus/${sample}"
    mkdir -p "$sample_dir"
    sample_joint_vcf="${sample_dir}/${sample}.joint.vcf.gz"
    sample_pass_vcf="${sample_dir}/${sample}.filtered.vcf.gz"
    consensus="${sample_dir}/${sample}.${label}.consensus.fa"
    consensus_tmp="${sample_dir}/.consensus_tmp"
    depth_fail_bed="${sample_dir}/${sample}.depth_fail.bed"
    vcf_fail_bed="${sample_dir}/${sample}.vcf_fail.bed"
    merged_mask_bed="${sample_dir}/${sample}.consensus_mask.bed"

    if ! bcftools query -l "$filtered_vcf" | grep -Fxq "$sample"; then
      echo "Sample ${sample} not found in ${filtered_vcf}; check BAM sample ID vs VCF header." >&2
      exit 1
    fi
    bcftools view -s "$sample" -Oz -o "$sample_joint_vcf" "$filtered_vcf"
    bcftools index -t "$sample_joint_vcf"
    bcftools filter \
      --threads "$threads" \
      -i "$sample_pass_expr" \
      -Oz -o "$sample_pass_vcf" "$sample_joint_vcf"
    bcftools index -t "$sample_pass_vcf"
    bedtools getfasta -fi "$ref" -bed "$filtered_bed" -fo "${sample_dir}/reference_targets.fa" 2>/dev/null || true
    build_depth_fail_bed "$bam" "$filtered_bed" "$min_depth" "$depth_fail_bed"
    build_vcf_fail_bed "$sample_joint_vcf" "$sample_fail_expr" "$vcf_fail_bed"
    merge_mask_beds "$depth_fail_bed" "$vcf_fail_bed" "$merged_mask_bed"
    build_region_consensus \
      "$sample_pass_vcf" \
      "$ref" \
      "$filtered_bed" \
      "$depth_fail_bed" \
      "$vcf_fail_bed" \
      "$consensus" \
      "$consensus_tmp"
    rm -rf "$consensus_tmp"
  done < "$bam_list"

  {
    echo -e "target_set\t${label}"
    echo -e "targets_bed\t${targets_bed}"
    echo -e "filtered_bed\t${filtered_bed}"
    echo -e "min_depth\t${min_depth}"
    echo -e "min_qual_joint\t${min_qual_joint}"
    echo -e "min_gq_per_sample\t${min_gq}"
    echo -e "min_alt_ad_per_sample\t${min_alt_ad}"
    echo -e "max_depth_per_sample\t${max_depth:-}"
    echo -e "include_samples\t${include_samples:-}"
    echo -e "exclude_samples\t${exclude_samples:-}"
    echo -e "exclude_flags\t${exclude_flags}"
    echo -e "per_sample_pass_expr\t${sample_pass_expr}"
    echo -e "per_sample_fail_expr\t${sample_fail_expr}"
    echo -e "consensus_masking\tbcftools consensus -m absolute coords (depth+vcf_fail) per region"
    echo -e "consensus_only\t${consensus_only}"
    echo -e "bam_count\t$(wc -l < "$bam_list" | tr -d " ")"
    echo -e "raw_vcf\t${raw_vcf}"
    echo -e "filtered_vcf\t${filtered_vcf}"
  } > "${outdir}/${label}.run_metadata.tsv"

  if [[ "$consensus_only" == "1" ]]; then
    echo "Rebuilt per-sample consensus for ${label} under ${outdir}" >&2
  else
    echo "Wrote variants and consensus for ${label} under ${outdir}" >&2
  fi
}

if [[ "$run_all" == "1" ]]; then
  call_target_set "qtl_interval" "$(resolve_targets_bed qtl_interval)"
  call_target_set "candidate_genes_lasius" "$(resolve_targets_bed candidate_genes_lasius)"
  call_target_set "candidate_genes_lasius_plus_10000bp" "$(resolve_targets_bed candidate_genes_lasius_plus_10000bp)"
else
  call_target_set "$bed_set" "$(resolve_targets_bed "$bed_set")"
fi
