# Pigment-trio variant callsets

Derived WGS products for three accessions mapped to *C. lasius*:

| SRA | Species |
|-----|---------|
| SRR18516535 | *C. lasius* |
| SRR18516557 | *C. bracteatus* |
| SRR18516550 | *C. villosissimus* |

## Files tracked here

| Path | Role |
|------|------|
| `candidate_genes_lasius/candidate_genes_lasius.filtered.vcf.gz` | Joint filtered genotypes |
| `candidate_genes_lasius/candidate_genes_lasius.csq.vcf.gz` | Consequence-annotated VCF (input for C1 helpers) |
| `candidate_genes_lasius/csq_consequence_summary.tsv` | Short csq summary |
| `candidate_genes_lasius/consensus/<SRR>/*.consensus.fa` | Per-sample consensus over candidate intervals |
| `candidate_genes_lasius/*.run_metadata.tsv` | Run provenance |

BAMs and FASTQs are **not** in this repository. Calling/phasing scripts live under `scripts/hpc/` and are meant for Hummingbird (or equivalent HPC). See [WGS_README.md](../../WGS_README.md).

Downstream local use (no HPC required):

```bash
python3 scripts/vill_c1_het_analysis.py
python3 scripts/build_vill_c1_consensus.py
```
