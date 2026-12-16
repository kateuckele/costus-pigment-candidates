#!/usr/bin/env python3
"""
Build per-gene multi-copy amino-acid FASTAs from:
  - lasius query reference(s)
  - ortholog_finder BLAST hits (ortholog_summary.tsv)

Configured via multicopy_genes in configs/orthologs.yaml.
Allenii Liftoff projections are excluded.
"""

from __future__ import annotations

import argparse
import csv
import os
import subprocess
from pathlib import Path

import yaml

CODON = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def run(cmd: list[str], cwd: Path | None = None) -> None:
    print("[RUN]", " ".join(cmd))
    subprocess.run(cmd, check=True, cwd=cwd)


def read_fasta(path: Path) -> list[tuple[str, str]]:
    out: list[tuple[str, str]] = []
    hdr, chunks = None, []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if hdr is not None:
                out.append((hdr, "".join(chunks)))
            hdr, chunks = line[1:], []
        elif line.strip():
            chunks.append(line.strip())
    if hdr is not None:
        out.append((hdr, "".join(chunks)))
    return out


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as fh:
        for hdr, seq in records:
            fh.write(f">{hdr}\n")
            for i in range(0, len(seq), 70):
                fh.write(seq[i : i + 70] + "\n")


def load_fai(genome: Path) -> dict[str, tuple[int, int, int, int]]:
    fai = {}
    for line in (genome.parent / (genome.name + ".fai")).read_text().splitlines():
        p = line.split("\t")
        fai[p[0]] = (int(p[1]), int(p[2]), int(p[3]), int(p[4]))
    return fai


def fetch_region(genome: Path, chrom: str, start: int, end: int) -> str:
    if start > end:
        start, end = end, start
    ln, offset, line_bases, line_width = load_fai(genome)[chrom]
    s0, e0 = start - 1, end
    chunks = []
    with genome.open("rb") as fh:
        for pos in range(s0, e0):
            file_pos = offset + (pos // line_bases) * line_width + (pos % line_bases)
            fh.seek(file_pos)
            chunks.append(fh.read(1).decode())
    return "".join(chunks).upper()


def revcomp(seq: str) -> str:
    comp = str.maketrans("ACGTN", "TGCAN")
    return seq.translate(comp)[::-1]


def translate_dna(seq: str) -> str:
    aa = []
    for i in range(0, len(seq) - 2, 3):
        aa.append(CODON.get(seq[i : i + 3], "X"))
    return "".join(aa)


def extract_via_blastn(blastn: str, query_nt: str, subject_dna: str, min_aa: int = 200) -> str | None:
    q_path = Path("/tmp/_mc_query.fa")
    s_path = Path("/tmp/_mc_subject.fa")
    q_path.write_text(f">query\n{query_nt}\n")
    s_path.write_text(f">subject\n{subject_dna}\n")
    cmd = [
        blastn, "-query", str(q_path), "-subject", str(s_path),
        "-outfmt", "6 qstart qend sstart send sstrand",
        "-evalue", "1e-20", "-max_target_seqs", "1",
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0 or not proc.stdout.strip():
        return None

    _, _, sstart, send, sstrand = proc.stdout.strip().split("\t")[:5]
    coding = revcomp(subject_dna) if sstrand == "minus" else subject_dna

    best_pep, best_score = "", -1
    for frame in range(3):
        aa = translate_dna(coding[frame:])
        pos = 0
        while pos < len(aa):
            m = aa.find("M", pos)
            if m == -1:
                break
            stop = aa.find("*", m)
            pep = aa[m:] if stop == -1 else aa[m:stop]
            if len(pep) >= min_aa and len(pep) > best_score:
                best_pep, best_score = pep, len(pep)
            pos = len(aa) if stop == -1 else stop + 1
    return best_pep or None


def longest_orf(seq: str, min_len: int = 200) -> str | None:
    best = ""
    for s in (seq, revcomp(seq)):
        for frame in range(3):
            aa = translate_dna(s[frame:])
            i = 0
            while i < len(aa):
                m = aa.find("M", i)
                if m == -1:
                    break
                stop = aa.find("*", m)
                pep = aa[m:] if stop == -1 else aa[m:stop]
                if len(pep) >= min_len and len(pep) > len(best):
                    best = pep
                i = len(aa) if stop == -1 else stop + 1
    return best or None


def gffread_translate(
    gffread: str, genome: Path, gff: Path, chrom: str, start: int, end: int, out_prefix: Path
) -> str | None:
    aa_out = Path(f"{out_prefix}_translated.fa")
    run([gffread, "-y", str(aa_out), "-g", str(genome), "-r", f"{chrom}:{start}-{end}", str(gff)])
    recs = read_fasta(aa_out)
    if not recs:
        return None
    return recs[0][1].replace("*", "")


def apply_summary_filters(rows: list[dict], cfg: dict) -> list[dict]:
    rows = [r for r in rows if r.get("source", "blast") != "liftoff"]
    for filt in cfg.get("summary_filters", []):
        qid = filt.get("query_id")
        if not qid:
            continue
        bad_copies = {str(x) for x in filt.get("exclude_copy_indices", [])}
        bad_subjects = {str(x) for x in filt.get("exclude_subjects", [])}
        if not bad_copies and not bad_subjects:
            continue
        rows = [
            r for r in rows
            if not (
                r["query_id"] == qid
                and (
                    (bad_copies and str(r.get("copy_index", "")) in bad_copies)
                    or (bad_subjects and str(r.get("subject", "")) in bad_subjects)
                )
            )
        ]
    return rows


def protein_from_ortholog_row(
    row: dict, cfg: dict, gffread: str, blastn: str, query_nt: str | None, min_orf_aa: int
) -> tuple[str, str] | None:
    meta = cfg["species"][row["species"]]
    genome = Path(meta["genome_fasta"])
    gff = Path(meta["gff3"])
    chrom = row["subject"]
    start, end = int(row["start"]), int(row["end"])
    tag = f"{row['query_id']}__{chrom}_{start}-{end}_copy{row['copy_index']}"
    out_prefix = Path(row["aa_fasta"]).with_suffix("").with_name(
        Path(row["aa_fasta"]).stem.replace("_translated", "")
    )

    aa_path = Path(row["aa_fasta"])
    if aa_path.exists() and aa_path.stat().st_size > 0:
        recs = read_fasta(aa_path)
        if recs:
            seq_id = recs[0][0].split()[0]
            return seq_id, recs[0][1].replace("*", "")

    pep = gffread_translate(gffread, genome, gff, chrom, start, end, out_prefix)
    if pep and len(pep) >= min_orf_aa:
        return tag, pep

    dna = fetch_region(genome, chrom, start, end)
    if query_nt:
        pep = extract_via_blastn(blastn, query_nt, dna, min_orf_aa)
        if pep:
            return f"{tag}_blastn", pep
    pep = longest_orf(dna, min_len=min_orf_aa)
    if pep:
        return f"{tag}_orf", pep
    return None


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="configs/orthologs.yaml")
    ap.add_argument("--summary", default="results/orthologs/ortholog_summary.tsv")
    ap.add_argument("--outdir", default="results/alignments+trees")
    args = ap.parse_args()

    root = Path(args.config).resolve().parent.parent
    cfg = yaml.safe_load((root / args.config).read_text())
    gffread = os.path.expanduser(cfg.get("tools", {}).get("gffread", "gffread"))
    blastn = os.path.expanduser(cfg.get("tools", {}).get("blastn", "blastn"))
    gene_cfg = cfg.get("multicopy_genes", {})

    summary_path = root / args.summary
    with summary_path.open() as fh:
        rows = apply_summary_filters(list(csv.DictReader(fh, delimiter="\t")), cfg)

    outdir = root / args.outdir
    outdir.mkdir(parents=True, exist_ok=True)

    for gene_name, meta in gene_cfg.items():
        qid = meta["query_id"]
        min_orf_aa = int(meta.get("min_orf_aa", 180))
        records: list[tuple[str, str]] = []

        qfa = root / meta["lasius_query"]
        qrecs = read_fasta(qfa)
        query_nt = None
        if qrecs:
            _, qseq = qrecs[0]
            query_nt = qseq

        tandem = meta.get("lasius_tandem")
        if tandem:
            for entry in tandem:
                tfa = root / entry["fasta"]
                trecs = read_fasta(tfa)
                if not trecs:
                    print(f"[WARN] Empty lasius tandem FASTA: {tfa}")
                    continue
                pep = translate_dna(trecs[0][1]).split("*")[0]
                gid = entry.get("gene_id", qid)
                copy = entry.get("copy", "1")
                interval = entry.get("interval", "")
                hdr = (
                    f"{gid}.lasius|{gene_name}|species=lasius|source=lasius_reference|"
                    f"copy={copy}"
                )
                if interval:
                    hdr += f"|{interval}"
                records.append((hdr, pep))
        elif qrecs:
            pep = translate_dna(query_nt).split("*")[0]
            records.append((f"{qid}.lasius|{gene_name}|source=lasius_reference", pep))

        gene_rows = [r for r in rows if r["query_id"] == qid]
        for r in sorted(gene_rows, key=lambda x: (x["species"], str(x.get("copy_index", "")))):
            got = protein_from_ortholog_row(r, cfg, gffread, blastn, query_nt, min_orf_aa)
            if not got:
                print(f"[WARN] No protein for {r['species']} {r['query_id']} copy={r.get('copy_index')}")
                continue
            seq_id, pep = got
            sp = r["species"].replace("Costus ", "").replace(" ", "_").lower()
            copy = r.get("copy_index", "1")
            hdr = (
                f"{seq_id}|{gene_name}|species={sp}|source=blast|copy={copy}|"
                f"{r['subject']}:{r['start']}-{r['end']}"
            )
            records.append((hdr, pep))

        out_fa = outdir / f"{gene_name}_candidates.fasta"
        write_fasta(out_fa, records)
        print(f"[DONE] {out_fa} ({len(records)} sequences)")


if __name__ == "__main__":
    main()
