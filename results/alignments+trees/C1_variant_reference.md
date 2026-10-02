# C1 variant and domain reference

Reference summary for cross-species C1 protein sequence comparisons among *Costus* candidate species. Amino-acid numbering follows **C. lasius g18066.t1** (300 aa; anthocyanin-regulatory R2R3-MYB).

## Species framing

| Species | Role in analysis | Pigment phenotype (flower parts) | C1 copies |
|---------|------------------|----------------------------------|-----------|
| *C. lasius* | Anth− reference sequence | Minimal anthocyanins (except bracts) | 1 |
| *C. bracteatus* | Anth+ reference sequence | Anthocyanin+ | 3 tandem copies |
| *C. allenii* | Test taxon (anth+); mosaic sequences | Anthocyanin+ | 3 copies (Chr6) |
| *C. pulverulentus* | Phylogenetic outgroup only | Outgroup for tree rooting | 1 |

Pulverulentus is **not** used as a phenotypic pole in the block chart. Lasius and bracteatus define lasius-like (anth−) vs brac-like (anth+) polarization.

## Key files

| File | Description |
|------|-------------|
| `C1_aligned.fa` | MAFFT protein alignment (lasius aa numbering) |
| `C1_tree.treefile` | IQ-TREE gene tree |
| `C1_variant_summary.tsv` | Variable sites and copy-level variant classes |
| `../figures/C1_tree_and_variant_blocks.pdf` | Publication figure (tree + polarized block chart) |
| `../../scripts/plot_c1_figure.R` | Figure generation script |

---

## Copy structure

- **Lasius:** 1 C1 (`g18066.t1`) + separate C1-like (`g18067.t1`; not in multi-copy FASTA)
- **Bracteatus:** 3 tandem C1 copies (`g26968`–`g26970`)
- **Allenii:** 3 Liftoff/Exonerate-patched copies on Chr6 (~3.72–3.77 Mb)
- **Pulverulentus:** 1 copy (`g16951.t1`)

### Near-identical copies

- **Allenii copy 1 vs copy 2:** differ at **aa 29 only** (G vs C). Identical at all other variable sites.
- **Bracteatus copies 2 vs 3:** identical in `C1_aligned.fa`; both differ from copy 1 at **aa 135** (G vs C).
- **IQ-TREE note:** Allenii copy 2 has a minimum branch length (`1e-6`) in the tree file because it is nearly identical to copy 1; the figure script balances sister-tip display lengths for visualization.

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

### What each region does

| Region | Approx. lasius range | Main role | Substitution importance (general) |
|--------|---------------------|-----------|-----------------------------------|
| N-term | 1–12 | Activation/modulation (less conserved) | Usually lower |
| R2 | 13–69 | DNA binding (HTH motif 1) | Moderate — can affect binding/stability |
| R3 | 70–120 | DNA binding (HTH motif 2) | Moderate — edge sites may affect partner interfaces |
| C-term | 121–300 | bHLH interaction, transactivation, allele-specific effects | **Often highest** for output/pigment differences |

The C-terminal half is frequently **disordered** (no classic Pfam domain) but is biologically important. Maize *C1* allelic variation affecting pigmentation often maps to the C-terminal region rather than the HTH cores.

### Would InterPro/Pfam add anything?

An InterProScan/Pfam run on lasius C1 would **not** change the conclusion that this is R2R3-MYB C1. It would add:

- **Direct** HMM-based boundaries on the lasius sequence (e.g. Pfam Myb_DNA-binding, PF00249)
- **E-values / bit scores** and citable accession numbers
- An independent check of the R2/R3 split (especially borderline sites like aa 115)

It would **not** likely annotate the C-terminal variable sites (122–244) beyond "C-term," because that region is typically unstructured in Pfam.

---

## Variable sites (complete panel)

**22 amino-acid sites** vary among the nine sequences in `C1_aligned.fa` (lasius, vill WGS consensus, allenii copies 1–3, brac copies 1–3, pulv). All are shown in the block chart and `C1_variant_summary.tsv`.

### Las/brac dimorphic sites (10)

Fixed between lasius (anth−) and brac copy 1 (anth+) reference sequences:

| aa | Domain | Lasius | Brac | Fixed las/brac | Phenotype correlation |
|----|--------|--------|------|----------------|----------------------|
| 37 | R2 | N | K | yes | Moderate — brac-like in pigment+ copies |
| 48 | R2 | E | K | yes | **Strong** — brac-like in all pigment+ copies; lasius WGS also K |
| 115 | R3 | R | S | yes | **Weak** — lasius-like in anth+ allenii copies 1–2 |
| 122 | C-term | N | D | yes | Mixed — brac-like in allenii c3 and vill |
| 136 | C-term | Q | H | yes | Mixed — brac-like in allenii c3 and vill |
| 172 | C-term | V | I | yes | Copy-specific — I172V in brac c1 only |
| 214 | C-term | H | P | yes | **Weak** — lasius-like in anth+ allenii copies 1–2 |
| 227 | C-term | E | G | yes | **Strong** — brac-like in all pigment+ copies |
| 228 | C-term | T | A | yes | **Strong** — brac-like in all pigment+ copies; lasius WGS also A |
| 244 | C-term | S | R | yes | **Strong** — brac-like in all pigment+ copies |

### Other variable sites (12)

Not las/brac fixed; still included in the full panel:

| aa | Domain | Pattern | Notes |
|----|--------|---------|-------|
| 12 | N-term | pulv T | Outgroup only |
| 29 | R2 | alle_c1 G | Copy-specific within allenii |
| 126 | C-term | vill N | Vill WGS-specific (K126N) |
| 135 | C-term | brac_c2/c3 G | Brac copy 2/3 vs copy 1/lasius (C) |
| 152 | C-term | pulv C | Outgroup only |
| 154 | C-term | alle_c3 H | Copy-specific within allenii |
| 180 | C-term | pulv S | Outgroup only |
| 183 | C-term | pulv S | Outgroup only |
| 192 | C-term | allenii G | Shared across all three allenii copies |
| 202 | C-term | vill T | Vill WGS-specific (M202T) |
| 260 | C-term | vill E | Vill WGS-specific (D260E) |
| 277 | C-term | pulv C | Outgroup; C-term linker (**W277C**); DELAPWALL otherwise conserved |

---

## Copy-level variant summary

Mosaic scores count lasius-like vs brac-like alleles at the **10 las/brac dimorphic sites** above (aa 37, 48, 115, 122, 136, 172, 214, 227, 228, 244).

| Copy | Class | L alleles | B alleles | % brac-like | Notes |
|------|-------|-----------|-----------|-------------|-------|
| Lasius | lasius-like | 10 | 0 | 0% | Anth− reference |
| Vill | brac-biased mosaic | 4 | 6 | 60% | WGS consensus; extra vill-only 126N, 202T, 260E |
| Allenii c1 | mosaic | 5 | 5 | 50% | Nearly identical to c2; shared V192G |
| Allenii c2 | mosaic | 5 | 5 | 50% | Differs from c1 at aa 29 only |
| Allenii c3 | brac-biased mosaic | 4 | 6 | 60% | D122, H136, H154L |
| Brac c1 | brac-like | 0 | 10 | 100% | I172V unique among brac copies |
| Brac c2 | brac-biased mosaic | 1 | 9 | 90% | Las-like at I172V; C135G vs c1 |
| Brac c3 | brac-biased mosaic | 1 | 9 | 90% | Identical to c2 |
| Pulv | outgroup | — | — | — | Mixed; not a phenotypic pole |

### Phylogeny (IQ-TREE, pulv-rooted)

- Pulv is outgroup to ingroup.
- Lasius + allenii form one clade; brac copies form a sister clade.
- Allenii c1 ≈ c2 (sisters); c3 is more divergent within the allenii clade.

---

## Functional interpretation

### How to think about mechanism

```
DNA binding (R2/R3)  →  Can C1 bind anthocyanin gene promoters?
        ↓
C-term + bHLH partner →  Can it recruit MBW partners and activate strongly?
        ↓
Copy number / expression →  How much functional C1 is present?
        ↓
Rest of pathway (CHI, F3'H, FLS, …) →  Complementary changes
```

### Site priority for functional hypotheses

**Tier 1 — strongest phenotype association in this dataset**

- **E227G, T228A, S244R** (C-term cluster): brac-like in all anth+ taxa and all allenii copies. Most consistent with anthocyanin output differences. Matches literature where C-terminal C1 variation affects activation/bHLH interaction.

- **E48K** (R2): brac-like in all pigment+ copies. Credible DNA-binding or stability effect; charge change (E→K) near HTH motif.

**Tier 2 — copy-specific or partial association**

- **D122, H136, H154L** (C-term): contribute to allenii c3 being the most brac-biased copy; may tune copy-specific function.

**Tier 3 — poor phenotype correlates in this dataset**

- **R115S, H214P**: brac differs from lasius, but anth+ allenii copies 1–2 retain the **lasius** state. C1 coding state at these sites alone does not explain the anth+ allenii phenotype; regulation, copy 3, C1-like, or other pathway genes may matter.

### Main conclusions (coding sequence)

1. No single C1 copy sequence in allenii fully matches lasius or brac — all are **mosaics**.
2. The **C-terminal block (227/228/244)** plus **E48K** best track pigment+ vs anth− polarization.
3. **C1 coding variation alone may not fully explain** the anth+ allenii phenotype given lasius-like residues at 115 and 214 in copies 1–2.
4. **Copy 3** (most brac-biased) and **expression/regulatory** differences warrant follow-up.

---

## Figure notes

Publication figure: `results/figures/C1_tree_and_variant_blocks.pdf`

- **Panel A:** IQ-TREE, rooted on *C. pulverulentus*
- **Panel B:** Polarized block chart at all **22** variable sites
- **Colors:** lasius-like `#FFBF00`, brac-like `#C35D55`, copy-unique `#D9D9D9`
- **Regenerate:** `Rscript scripts/plot_c1_figure.R`

---

## Caveats

- Correlation ≠ causation; no site-directed mutagenesis or transgenic tests yet.
- Allenii annotations are Liftoff + Exonerate patches; one extra aa in copy 1 (301 aa) with correct C-term motif after G insertion fix.
- Paralog copies are not segregating population alleles; interpret as **copy-specific sequences**, not alleles segregating within a species.
- Pulv used for phylogeny only; do not polarize phenotype against pulv.
- WGS validation of the allenii Chr6 extra **G** at the C1 3′ exon (~3750892) is pending.

---

## Suggested follow-ups

1. InterProScan on lasius g18066.t1 for manuscript-ready Pfam coordinates.
2. Map allenii C1 copies onto QTL coordinates.
3. Copy-specific expression (Nanopore RNA-seq) for allenii c1/c2/c3.
4. Extend block-chart approach to CHI1, F3′H, FLS, and other candidates.
5. WGS read mapping at the allenii C1 extra-G locus.

*Last updated: 2026-07-30*
