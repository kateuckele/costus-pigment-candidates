#!/usr/bin/env bash
# Shared path defaults for costus-pigment-candidates (source from other scripts).
# Override any variable before sourcing, or set BASE explicitly.

if [[ -z "${PIGMENT_REPO_ROOT:-}" ]]; then
  PIGMENT_REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
fi

# Repo-native layout: config/sra_pigment_trio.txt marks this project root.
if [[ -f "${PIGMENT_REPO_ROOT}/config/sra_pigment_trio.txt" ]]; then
  export PIGMENT_REPO_LAYOUT=1
  export BASE="${BASE:-${PIGMENT_REPO_ROOT}}"
  export LASIUS_REF="${LASIUS_REF:-${BASE}/data/genomes/C.lasius_genome_NCBI.fasta}"
  export TARGETS_DIR="${TARGETS_DIR:-${BASE}/results/targets}"
  export SRA_LIST="${SRA_LIST:-${BASE}/config/sra_pigment_trio.txt}"
  export SAMPLES_TSV="${SAMPLES_TSV:-${BASE}/config/samples_pigment_trio.tsv}"
  # BAMs live on HPC scratch, not in this repo. Set BAMS_DIR when re-running calling.
  export BAMS_DIR="${BAMS_DIR:-}"
  export CSQ_BUNDLE="${CSQ_BUNDLE:-${BASE}/data/reference/csq}"
  export VARIANTS_ROOT="${VARIANTS_ROOT:-${BASE}/results/variants_pigment_trio}"
fi
