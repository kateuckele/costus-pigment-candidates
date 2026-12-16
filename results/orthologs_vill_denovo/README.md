# Vill C1 from MEGAHIT denovo (`ctg0002459`)

Chosen *C. villosissimus* C1 sequence for gene trees / variant block (display tip: **C. villosissimus (1×)** — no “denovo” in figure labels).

| File | Content |
|------|---------|
| `vill_C1_denovo.faa` / `vill_C1_denovo_full.faa` | Full protein (**300 aa**) |
| `vill_C1_denovo_cds.fna` / `vill_C1_denovo_full_cds.fna` | Full CDS (**903 bp** incl. stop) |
| `vill_C1_denovo_orf7.faa` (+ `_cds.fna`) | C-terminal exon only (superseded for trees) |

## Exon stitch (lasius g18066–guided)

| Exon | Contig coords (+) | Length | Notes |
|------|-------------------|-------:|-------|
| 1 | 25693–25828 | 136 bp | blastn vs lasius CDS exon 1 |
| 2 | 26661–26790 | 130 bp | blastn vs lasius CDS exon 2 |
| 3 | 27772–28408 | 637 bp | blastn vs lasius CDS exon 3 (incl. stop) |

**Missing N-term residues:** none (starts `MVKA…`, full 300 aa).  
**Not for trees:** mapped WGS consensus `../alignments+trees/vill_C1_lasius_consensus.fa` (variant context only).
