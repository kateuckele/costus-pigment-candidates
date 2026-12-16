#!/usr/bin/env python3
"""
Add Exonerate protein2genome models to a working copy of the allenii GFF
at BLAST hit intervals that lack usable native/Liftoff annotation.

Original Allenii_annotation.gff3 is preserved; output goes to
Allenii_annotation.patched.gff3 (and a .bak copy on first run).
"""

from __future__ import annotations

import argparse
import csv
import os
import re
import shutil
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


def translate_dna(seq: str) -> str:
    aa = []
    for i in range(0, len(seq) - 2, 3):
        aa.append(CODON.get(seq[i : i + 3], "X"))
    return "".join(aa)


def read_fasta(path: Path) -> tuple[str, str]:
    hdr, chunks = None, []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if hdr is not None:
                return hdr, "".join(chunks)
            hdr = line[1:].split()[0]
            chunks = []
        elif line.strip():
            chunks.append(line.strip())
    if hdr is None:
        raise ValueError(f"No FASTA records in {path}")
    return hdr, "".join(chunks)


def write_fasta(path: Path, seq_id: str, seq: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    body = "\n".join(seq[i : i + 70] for i in range(0, len(seq), 70))
    path.write_text(f">{seq_id}\n{body}\n")


def load_fai(genome: Path) -> dict[str, tuple[int, int, int, int]]:
    fai = {}
    for line in (genome.parent / (genome.name + ".fai")).read_text().splitlines():
        p = line.split("\t")
        fai[p[0]] = (int(p[1]), int(p[2]), int(p[3]), int(p[4]))
    return fai


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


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


def load_summary_rows(path: Path, species: str = "Costus allenii") -> list[dict]:
    with path.open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return [
        r for r in rows
        if r["species"] == species and r.get("source", "blast") == "blast"
    ]


def prepare_query_fasta(root: Path, qid: str, meta: dict, outdir: Path) -> tuple[Path, str]:
    if meta.get("protein_fasta"):
        src = root / meta["protein_fasta"]
        seq_id, seq = read_fasta(src)
        out = outdir / f"{qid}_query.protein.fa"
        write_fasta(out, seq_id, seq.replace("*", ""))
        return out, seq_id
    src = root / meta["transcript_fasta"]
    _, nt = read_fasta(src)
    pep = translate_dna(nt).split("*")[0]
    out = outdir / f"{qid}_query.protein.fa"
    write_fasta(out, qid, pep)
    return out, qid


def parse_exonerate_gff(stdout: str) -> list[dict]:
    rows = []
    in_dump = False
    for line in stdout.splitlines():
        if line.startswith("# --- START OF GFF DUMP ---"):
            in_dump = True
            continue
        if line.startswith("# --- END OF GFF DUMP ---"):
            break
        if not in_dump or line.startswith("#") or not line.strip():
            continue
        p = line.split("\t")
        if len(p) < 9:
            continue
        rows.append({
            "seqname": p[0],
            "source": p[1],
            "feature": p[2],
            "start": int(p[3]),
            "end": int(p[4]),
            "score": p[5],
            "strand": p[6],
            "phase": p[7],
            "attrs": p[8],
        })
    return rows


def run_exonerate(exonerate: str, query: Path, target: Path, min_percent: int) -> str:
    cmd = [
        os.path.expanduser(exonerate),
        "--model", "protein2genome",
        "--showtargetgff",
        f"--percent", str(min_percent),
        "--query", str(query),
        "--target", str(target),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(proc.stderr or proc.stdout or "exonerate failed")
    return proc.stdout


def fix_c1_cterm_exons(
    genome: Path,
    chrom: str,
    exons: list[tuple[int, int]],
    strand: str,
) -> list[tuple[int, int]] | None:
    """
    Exonerate C1 models on allenii pick up an extra G (CTAGGGGG vs CTAGGGG)
    in the 3' exon, shifting the C-terminal reading frame. Split that exon to
    skip the spurious base and extend 3' to the in-frame TAG stop (DELAPWALL).
    """
    if strand != "-" or len(exons) < 3:
        return None

    genomic_exons = sorted(exons)
    terminal_lo, terminal_hi = genomic_exons[0]
    terminal_seq = revcomp(fetch_region(genome, chrom, terminal_lo, terminal_hi))
    pattern = "CTAGGGGGATGAA"
    idx = terminal_seq.find(pattern)
    if idx < 0:
        return None

    skip_pos = terminal_hi - (idx + 7)
    part_a = (skip_pos + 1, terminal_hi)
    upstream = [(lo, hi) for lo, hi in genomic_exons[1:]]
    best_lo = terminal_lo
    for test_lo in range(terminal_lo, max(1, terminal_lo - 50), -1):
        transcript_exons = upstream + [part_a, (test_lo, skip_pos - 1)]
        transcript_exons.sort(key=lambda seg: seg[1], reverse=True)
        cds = "".join(
            revcomp(fetch_region(genome, chrom, seg_lo, seg_hi))
            for seg_lo, seg_hi in transcript_exons
        )
        aa = translate_dna(cds)
        pep = aa.split("*")[0]
        stops = [i + 1 for i, c in enumerate(aa) if c == "*"]
        if len(pep) == 301 and stops and stops[0] == 302 and pep.endswith("DELAPWALL"):
            best_lo = test_lo
            break
    else:
        return None

    return sorted(upstream + [(best_lo, skip_pos - 1), (skip_pos + 1, terminal_hi)])


def exonerate_to_gff3(
    exons: list[tuple[int, int]],
    chrom: str,
    gene_id: str,
    gene_name: str,
    query_id: str,
    copy_index: str,
    strand: str,
) -> list[str]:
    if not exons:
        return []

    g_start = min(s for s, _ in exons)
    g_end = max(e for _, e in exons)
    tid = f"{gene_id}.t1"
    out = [
        f"##patch-blast {gene_name} query={query_id} copy={copy_index}",
        (
            f"{chrom}\texonerate:protein2genome:local\tgene\t{g_start}\t{g_end}\t.\t{strand}\t."
            f"\tID={gene_id};Name={gene_name};patch_source=blast_exonerate;query_id={query_id};copy_index={copy_index}"
        ),
        (
            f"{chrom}\texonerate:protein2genome:local\ttranscript\t{g_start}\t{g_end}\t.\t{strand}\t."
            f"\tID={tid};Parent={gene_id}"
        ),
    ]

    for i, (gs, ge) in enumerate(exons, start=1):
        exon_id = f"{gene_id}.exon{i}"
        out.append(
            f"{chrom}\texonerate:protein2genome:local\texon\t{gs}\t{ge}\t.\t{strand}\t."
            f"\tID={exon_id};Parent={tid};gene_id={gene_id};transcript_id={tid}"
        )
        out.append(
            f"{chrom}\texonerate:protein2genome:local\tCDS\t{gs}\t{ge}\t.\t{strand}\t."
            f"\tID={exon_id}.cds;Parent={tid};gene_id={gene_id};transcript_id={tid}"
        )

    if strand == "+":
        out.append(
            f"{chrom}\texonerate:protein2genome:local\tstart_codon\t{g_start}\t{g_start + 2}\t.\t+\t0"
            f"\tID={gene_id}.start;Parent={tid}"
        )
        out.append(
            f"{chrom}\texonerate:protein2genome:local\tstop_codon\t{g_end - 2}\t{g_end}\t.\t+\t0"
            f"\tID={gene_id}.stop;Parent={tid}"
        )
    else:
        out.append(
            f"{chrom}\texonerate:protein2genome:local\tstart_codon\t{g_end - 2}\t{g_end}\t.\t-\t0"
            f"\tID={gene_id}.start;Parent={tid}"
        )
        out.append(
            f"{chrom}\texonerate:protein2genome:local\tstop_codon\t{g_start}\t{g_start + 2}\t.\t-\t0"
            f"\tID={gene_id}.stop;Parent={tid}"
        )
    return out


def validate_translation(gffread: str, genome: Path, gff: Path, chrom: str, start: int, end: int) -> tuple[int, str, str]:
    aa_out = Path("/tmp/_patch_validate.fa")
    subprocess.run(
        [gffread, "-y", str(aa_out), "-g", str(genome), "-r", f"{chrom}:{start}-{end}", str(gff)],
        check=True,
        capture_output=True,
        text=True,
    )
    if not aa_out.exists() or aa_out.stat().st_size == 0:
        return 0, "", ""
    _, seq = read_fasta(aa_out)
    pep = seq.replace("*", "")
    return len(pep), pep[:30], pep[-12:]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="configs/allenii_blast_patch.yaml")
    args = ap.parse_args()

    root = Path(args.config).resolve().parent.parent
    cfg = yaml.safe_load((root / args.config).read_text())
    exonerate = cfg["tools"]["exonerate"]
    gffread = cfg["tools"]["gffread"]
    genome = root / cfg["genome_fasta"]
    source_gff = root / cfg["source_gff"]
    patched_gff = root / cfg["patched_gff"]
    backup_gff = root / cfg["backup_gff"]
    outdir = root / cfg["outdir"]
    outdir.mkdir(parents=True, exist_ok=True)

    if not backup_gff.exists():
        shutil.copy2(source_gff, backup_gff)
        print(f"[BACKUP] {backup_gff}")

    shutil.copy2(source_gff, patched_gff)
    patch_lines = [
        "##gff-version 3",
        "##patch-date 2026-07-28",
        "##patch-note Exonerate protein2genome models at allenii BLAST hit regions (see configs/allenii_blast_patch.yaml)",
    ]

    summary_rows = load_summary_rows(root / cfg["ortholog_summary"])
    report_lines = [
        "Allenii BLAST-region Exonerate patch report",
        f"Source GFF: {source_gff.relative_to(root)}",
        f"Patched GFF: {patched_gff.relative_to(root)}",
        "",
        f"{'gene':<10} {'query':<12} {'region':<28} {'copy':<6} {'query_src':<8} {'aa_len':<6} status",
        "-" * 95,
    ]

    query_cache: dict[str, Path] = {}
    query_names: dict[str, str] = {}

    for row in sorted(summary_rows, key=lambda r: (r["query_id"], r["subject"], int(r["start"]))):
        qid = row["query_id"]
        if qid not in cfg["queries"]:
            continue
        qmeta = cfg["queries"][qid]
        gene_name = qmeta["gene_name"]
        copy_index = row.get("copy_index", "1")
        chrom = row["subject"]
        start = max(1, int(row["start"]) - cfg["extra_padding_bp"])
        end = int(row["end"]) + cfg["extra_padding_bp"]

        if qid not in query_cache:
            qpath, qname = prepare_query_fasta(root, qid, qmeta, outdir)
            query_cache[qid] = qpath
            query_names[qid] = qname

        region_fa = outdir / f"{gene_name}_{chrom}_{start}-{end}.fa"
        seq = fetch_region(genome, chrom, start, end)
        write_fasta(region_fa, chrom, seq)

        stdout = run_exonerate(exonerate, query_cache[qid], region_fa, cfg["exonerate_min_percent"])
        parsed = parse_exonerate_gff(stdout)
        exon_rows = sorted(
            (r["start"], r["end"]) for r in parsed if r["feature"] == "exon"
        )
        if not exon_rows:
            gff_lines = []
            gene_id = ""
        else:
            strand = next(r["strand"] for r in parsed if r["feature"] == "exon")
            genomic_exons = [
                (s + start - 1, e + start - 1) for s, e in exon_rows
            ]
            if gene_name == "C1":
                fixed = fix_c1_cterm_exons(genome, chrom, genomic_exons, strand)
                if fixed:
                    genomic_exons = fixed
                    print(f"[C1-FIX] {chrom} copy={copy_index} terminal exon split for DELAPWALL")
            safe_chrom = re.sub(r"[^A-Za-z0-9_]", "_", chrom)
            gene_id = f"alle_patch_{gene_name}_{safe_chrom}_copy{copy_index}"
            gff_lines = exonerate_to_gff3(
                genomic_exons, chrom, gene_id, gene_name, qid, copy_index, strand
            )
        if not gff_lines:
            report_lines.append(
                f"{gene_name:<10} {qid:<12} {chrom}:{start}-{end:<12} {copy_index:<6} {qmeta['source']:<8} {'0':<6} FAIL"
            )
            print(f"[FAIL] No exonerate model for {gene_name} {chrom}:{start}-{end} copy={copy_index}")
            continue

        patch_lines.extend(gff_lines)
        patch_block = outdir / f"{gene_id}.gff3"
        patch_block.write_text("\n".join(gff_lines) + "\n")

        aa_len, prefix, suffix = validate_translation(
            gffread, genome, patch_block, chrom, start, end
        )
        if gene_name == "C1":
            status = "OK" if aa_len >= 298 and suffix.endswith("DELAPWALL") else "CTERM"
        else:
            status = "OK" if aa_len >= 150 else "SHORT"
        report_lines.append(
            f"{gene_name:<10} {qid:<12} {chrom}:{start}-{end:<12} {copy_index:<6} {qmeta['source']:<8} {aa_len:<6} {status} {prefix}"
        )
        print(f"[OK] {gene_id} aa_len={aa_len} query={qmeta['source']}")

    with patched_gff.open("a") as fh:
        fh.write("\n" + "\n".join(patch_lines[3:]) + "\n")

    report_path = outdir / "patch_report.txt"
    report_path.write_text("\n".join(report_lines) + "\n")
    print(f"[DONE] {patched_gff}")
    print(f"[DONE] {report_path}")


if __name__ == "__main__":
    main()
