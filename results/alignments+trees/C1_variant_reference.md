# C1 variant and domain reference

Reference summary for cross-species C1 protein sequence comparisons among *Costus* candidate species. Amino-acid numbering follows **C. lasius g18066.t1 copy 1** (300 aa; anthocyanin-regulatory R2R3-MYB). *C. lasius* g18067.t1 is treated as **tandem C1 copy 2** (paralog by local duplication), not a separate “C1-like” biology class.

## Species framing

| Species | Role in analysis | Pigment phenotype (flower parts) | C1 copies |
|---------|------------------|----------------------------------|-----------|
| *C. lasius* | Anth− reference sequence | Minimal anthocyanins (except bracts) | **2 tandem copies** (g18066, g18067) |
| *C. bracteatus* | Anth+ reference sequence | Anthocyanin+ | 3 tandem copies |
| *C. allenii* | Test taxon (anth+); mosaic sequences | Anthocyanin+ | 3 copies (Chr6) |
| *C. pulverulentus* | Phylogenetic outgroup only | Outgroup for tree rooting | 1 |

Pulverulentus is **not** used as a phenotypic pole in the block chart. Lasius **copy 1** and bracteatus **copy 1** define lasius-like (anth−) vs brac-like (anth+) polarization.

## Key files

| File | Description |
|------|-------------|
| `C1_candidates.fasta` | Multi-copy protein set (lasius copy 1 + copy 2; **Vill tip = MEGAHIT denovo orf7**) |
| `C1_aligned.fa` | MAFFT protein alignment (lasius copy-1 aa numbering) |
| `C1_tree.treefile` / `C1_tree.tre` | IQ-TREE gene tree |
| `C1_variant_summary.tsv` | Variable sites and copy-level variant classes |
| `../orthologs_vill_denovo/vill_C1_denovo_orf7.faa` (+ `_cds.fna`) | Chosen Vill C1 tree sequence (orf7 on `ctg0002459`) |
| `vill_C1_lasius_consensus.fa` | **Mapped** WGS consensus protein — kept for variant context only; **not** the tree tip |
| `../figures/C1_tree_and_variant_blocks.pdf` | Publication figure (tree + polarized block chart) |
| `../../scripts/plot_c1_figure.R` | Figure generation script |

## Genomic intervals (lasius GFF)

| Copy | Gene | Transcript | Chrom6 interval | Target ID |
|------|------|------------|-----------------|-----------|
| 1 | g18066 | g18066.t1 | 3916602–3919212 (−) | `lasius_C1_g18066` |
| 2 | g18067 | g18067.t1 | 3941292–3943932 (−) | `lasius_C1_g18067` |

Both intervals are in `config/candidate_loci.tsv`, `results/targets/candidate_genes_lasius.bed`, and the pigment-trio CSQ GFF. WhatsHap / het helpers default to both copies (see `scripts/hpc/phase_c1_whatshap.sh`, `scripts/vill_c1_het_analysis.py`).

---

## Copy structure

- **Lasius:** 2 tandem C1 copies (`g18066` = copy 1; `g18067` = copy 2)
- **Bracteatus:** 3 tandem C1 copies (`g26968`–`g26970`)
- **Allenii:** 3 Liftoff/Exonerate-patched copies on Chr6 (~3.72–3.77 Mb)
- **Pulverulentus:** 1 copy (`g16951.t1`)
- **Villosissimus:** Tree tip is **MEGAHIT denovo orf7** (`ctg0002459:27758–28407`, 216 aa C-terminal exon; copy1-like). Mapped WGS consensus at the lasius copy-1 locus remains in `vill_C1_lasius_consensus.fa` for variant context only (do not use as the tree tip; stale N126 vs denovo/VCF/consensus DNA K126).

### Near-identical / informative copy differences

- **Lasius copy 1 vs copy 2:** differ at several sites including aa 48, 115, 122, 125, 223, 228, 230, 244, 291 (copy 2 is a mosaic relative to copy 1 / brac polarization).
- **Allenii copy 1 vs copy 2:** differ at **aa 29 only** (G vs C) in prior releases; re-check `C1_aligned.fa` after rebuilds.
- **IQ-TREE:** nearly identical tips may receive minimum branch lengths (`1e-6`); the figure script balances sister-tip display lengths for visualization.

---

## Domain architecture

C1 is an **R2R3-MYB** transcription factor acting in the MBW (MYB–bHLH–WD40) complex to regulate anthocyanin biosynthesis genes.

### How domain labels were assigned

Domain tags in the publication figure are **not** from InterProScan on the Costus sequences. They combine:

1. **MYB_annotator** on lasius `g18066.t1`  
   - Confirms R2R3-MYB  
   - Matched segment: **aa 13–113**  
   - Source: `data/myb_annotator/g18066_MYB_domain_check.txt`

2. **Maize C1 ortholog** (UniProt **P10290**)  
   - HTH myb-type 1 (R2): maize aa 9–65  
   - HTH myb-type 2 (R3): maize aa 66–116  
   - C-terminal: maize aa 117+

3. **Coordinate transfer** to lasius numbering via the conserved R2R3 block (~**+4 aa** N-terminal offset vs maize), giving approximate lasius boundaries:
   - **R2:** aa 13–69
   - **R3:** aa 70–120
   - **C-term:** aa 121–300

---

## Variable sites (complete panel)

**26 amino-acid sites** vary among the ten sequences in `C1_aligned.fa` (lasius copies 1–2, vill **denovo orf7**, allenii copies 1–3, brac copies 1–3, pulv). All are shown in the block chart and `C1_variant_summary.tsv`. Vill denovo does not cover N-terminal sites before ~aa89 (gaps in the block chart).

### Las/brac dimorphic sites (10)

Fixed between lasius **copy 1** (anth−) and brac **copy 1** (anth+) reference sequences in the current alignment:

| aa | Domain | Lasius c1 | Brac c1 | Notes |
|----|--------|-----------|---------|-------|
| 37 | R2 | N | K | |
| 48 | R2 | E | K | Lasius copy 2 is brac-like (K) |
| 115 | R3 | R | S | Lasius copy 2 is brac-like (S) |
| 122 | C-term | N | D | Lasius copy 2 is brac-like (D) |
| 135 | C-term | C | G | Brac copy 3 retains C in this alignment |
| 136 | C-term | Q | H | |
| 214 | C-term | H | P | |
| 227 | C-term | E | G | Lasius copy 2 remains E |
| 228 | C-term | T | A | Lasius copy 2 is brac-like (A) |
| 244 | C-term | S | R | Lasius copy 2 is brac-like (R) |

### Lasius copy-2–informative sites

| aa | Domain | Copy1 | Copy2 | Notes |
|----|--------|-------|-------|-------|
| 125 | C-term | R | H | Copy-unique |
| 223 | C-term | I | T | Copy-unique |
| 230 | C-term | D | N | Copy-unique |
| 291 | C-term | G | R | Copy-unique |

Plus shared polarization sites above where copy 2 matches brac (48, 115, 122, 228, 244) or retains lasius (227).

---

## Copy-level variant summary

Mosaic scores count lasius-like vs brac-like alleles at the **10 las/brac dimorphic sites** above (relative to lasius copy 1 / brac copy 1). See `C1_variant_summary.tsv` for the live table.

| Copy | Class (approx.) | Notes |
|------|-----------------|-------|
| Lasius c1 | lasius-like | Anth− reference |
| Lasius c2 | mosaic (~50% brac-like) | Tandem paralog; not “C1-like” biology chase |
| Vill denovo | brac-biased mosaic (scored sites) | MEGAHIT orf7 tree tip; N-term gaps |
| Allenii c1–c3 | mosaics | Copy-specific residues retained |
| Brac c1–c3 | brac-like / near-brac | Anth+ pole |
| Pulv | outgroup | Phylogeny only |

### Phylogeny (IQ-TREE, pulv-rooted)

Rebuild with MAFFT `--auto` + IQ-TREE ModelFinder Plus, 1,000 UFBoot, pulverulentus outgroup (`scripts/run_mafft_iqtree.py`). Tandem copies within a species are treated as paralogs.

---

## Figure notes

Publication figure: `results/figures/C1_tree_and_variant_blocks.pdf`

- **Panel A:** IQ-TREE, rooted on *C. pulverulentus*
- **Panel B:** Polarized block chart at all variable sites (includes lasius copy 2)
- **Colors:** lasius-like `#FFBF00`, brac-like `#C35D55`, copy-unique `#D9D9D9`
- **Regenerate:** `Rscript scripts/plot_c1_figure.R`

---

## Caveats

- Correlation ≠ causation; no site-directed mutagenesis or transgenic tests yet.
- Lasius copy 2 is a **tandem duplicate / paralog**; do not interpret as a separate ortholog class beyond representing both copies.
- Paralog copies are not segregating population alleles; interpret as **copy-specific sequences**.
- Pulv used for phylogeny only; do not polarize phenotype against pulv.
- Mapped Vill WGS consensus remains anchored to the **copy-1** interval for variant context (`vill_C1_lasius_consensus.fa`); gene trees use denovo orf7 instead.
- Denovo recovers one high-%id C1 locus (no resolved tandem copy2); see store docs on denovo vs mapped.

---

*Last updated: 2026-12-15 (America/Los_Angeles) — Vill tree tip switched to MEGAHIT denovo orf7*
