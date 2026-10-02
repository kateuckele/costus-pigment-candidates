# HPC / WGS scripts (pigment trio)

These scripts document how the pigment-trio VCFs were produced on Hummingbird. They are **not** part of the default laptop workflow for orthologs, alignments, or trees.

Typical cluster layout:

- BAMs: `/hb/scratch/kuckele/candidate_color_loci/bams/<SRR>/…markdup.bam`
- Repo checkout on a filesystem visible to SLURM
- Outputs written to `results/variants_pigment_trio/` (also committed in git for reuse)

See [WGS_README.md](../../WGS_README.md) for the full archival runbook.
