# Pigment-trio WGS (HPC archival)

This repository is organized around **comparative ortholog analysis**. WGS for three accessions supplies genotypes and a *C. villosissimus* C1 consensus that lack a genome assembly. Heavy steps (mapping, joint calling, WhatsHap, csq) were run on Hummingbird; **derived callsets are committed** under `results/variants_pigment_trio/`.

| SRA | Species | Role |
|-----|---------|------|
| SRR18516535 | *C. lasius* | Floral anthocyanin lost |
| SRR18516557 | *C. bracteatus* | Pigmented (nectar guides) |
| SRR18516550 | *C. villosissimus* | Floral loss; no genome assembly |

BAMs and FASTQs are **not** stored here. Mapping products live on cluster scratch:

```text
/hb/scratch/kuckele/candidate_color_loci/bams/<SRR>/<SRR>.lasius_genome.sorted.markdup.bam
```

## What is in git (use these)

```text
results/variants_pigment_trio/candidate_genes_lasius/
  candidate_genes_lasius.filtered.vcf.gz   # joint trio genotypes
  candidate_genes_lasius.csq.vcf.gz        # consequence annotation
  consensus/<SRR>/*.consensus.fa
  csq_consequence_summary.tsv
  *.run_metadata.tsv
```

Local downstream (no cluster):

```bash
python3 scripts/vill_c1_het_analysis.py
python3 scripts/build_vill_c1_consensus.py
```

**Vill C1 for gene trees:** MEGAHIT denovo full CDS (3 exons) — `results/orthologs_vill_denovo/vill_C1_denovo.faa` (in `C1_candidates.fasta`; figure tip label *C. villosissimus* 1×).  
Mapped WGS consensus (variant context only, not the tree tip): `results/alignments+trees/vill_C1_lasius_consensus.fa` (see `C1_variant_reference.md`).

## Re-running on Hummingbird (optional)

Only needed if you regenerate callsets. Scripts are under `scripts/hpc/`.

```bash
# from a cluster checkout of this repo
export BAMS_DIR=/hb/scratch/kuckele/candidate_color_loci/bams

# one-time: BED targets + csq GFF/FASTA bundle
python3 scripts/build_targets.py --root .
bash scripts/hpc/fix_gff_for_csq.sh --base . --write-fasta

# submit joint calling
bash scripts/hpc/submit_call_wgs_variants_pigment_trio.sh

# or interactive / after BAMs are set:
BED_SET=candidate_genes_lasius bash scripts/hpc/call_wgs_variants_pigment_trio.sh

# phasing + csq
bash scripts/hpc/run_phase_csq_pigment_trio.sh
```

### Environment overrides

Scripts source `scripts/common.sh` when `config/sra_pigment_trio.txt` is present.

- `BASE` — repo root
- `BAMS_DIR` — **required** for calling (no default under `data/`)
- `VARIANTS_ROOT` — default `results/variants_pigment_trio`
- `VCF_DIR` / `VCF` — for Python helpers

## Relationship to ortholog workflow

Ortholog extraction, MAFFT/IQ-TREE, and figure scripts do not require BAMs. They use genome/annotation inputs under `data/` (gitignored assemblies). For villosissimus C1 trees, use the denovo full CDS protein; trio VCFs/mapped consensus remain available for genotype/variant context.
