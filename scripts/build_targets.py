#!/usr/bin/env python3
"""Build BED and FASTA target files for Costus candidate-locus analyses.

Inputs are curated TSVs in config/. Coordinates are 1-based inclusive.
BED output is 0-based half-open.
"""

from __future__ import annotations

import argparse
import csv
import sys
import textwrap
from collections import defaultdict
from pathlib import Path


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def fasta_lengths(fai_path: Path) -> dict[str, int]:
    lengths: dict[str, int] = {}
    if not fai_path.exists():
        return lengths
    with fai_path.open() as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                lengths[parts[0]] = int(parts[1])
    return lengths


def bed_start(start_1based: int) -> int:
    return max(0, start_1based - 1)


def clamp_interval(seqid: str, start: int, end: int, lengths: dict[str, int]) -> tuple[int, int]:
    start = max(1, start)
    if seqid in lengths:
        end = min(end, lengths[seqid])
    if end < start:
        raise ValueError(f"Invalid interval after clamping: {seqid}:{start}-{end}")
    return start, end


def write_bed(path: Path, rows: list[list[str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerows(rows)


def load_fasta_sequence(fasta: Path, seqid: str, start: int, end: int) -> str:
    """Extract a sequence interval with a streaming FASTA parser."""
    current = None
    offset = 0
    chunks: list[str] = []
    wanted = False
    with fasta.open() as handle:
        for raw in handle:
            line = raw.rstrip("\n")
            if line.startswith(">"):
                current = line[1:].split()[0]
                offset = 0
                wanted = current == seqid
                if chunks and not wanted:
                    break
                continue
            if not wanted:
                continue
            line_len = len(line)
            line_start = offset + 1
            line_end = offset + line_len
            if line_end >= start and line_start <= end:
                left = max(start, line_start) - line_start
                right = min(end, line_end) - line_start + 1
                chunks.append(line[left:right])
            offset += line_len
            if offset >= end:
                break
    if not chunks:
        raise ValueError(f"Could not extract {seqid}:{start}-{end} from {fasta}")
    return "".join(chunks)


def wrap(seq: str, width: int = 80) -> str:
    return "\n".join(textwrap.wrap(seq, width))


def build(args: argparse.Namespace) -> None:
    root = Path(args.root).resolve()
    outdir = root / args.outdir
    outdir.mkdir(parents=True, exist_ok=True)

    loci = read_tsv(root / args.loci)
    qtls = read_tsv(root / args.qtl)
    flank_bp = args.flank_bp

    by_reference: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in loci:
        by_reference[row["reference_fasta"]].append(row)

    gene_bed_rows: list[list[str]] = []
    flank_bed_rows: list[list[str]] = []
    qtl_bed_rows: list[list[str]] = []

    for row in qtls:
        reference = root / row["reference_fasta"]
        lengths = fasta_lengths(reference.with_suffix(reference.suffix + ".fai"))
        start, end = clamp_interval(row["seqid"], int(row["start"]), int(row["end"]), lengths)
        qtl_bed_rows.append([
            row["seqid"],
            str(bed_start(start)),
            str(end),
            row["target_id"],
            "0",
            row["strand"],
        ])

    for row in loci:
        reference = root / row["reference_fasta"]
        lengths = fasta_lengths(reference.with_suffix(reference.suffix + ".fai"))
        start, end = clamp_interval(row["seqid"], int(row["start"]), int(row["end"]), lengths)
        label = row["target_id"]
        gene_bed_rows.append([row["seqid"], str(bed_start(start)), str(end), label, "0", row["strand"]])
        flank_start, flank_end = clamp_interval(row["seqid"], start - flank_bp, end + flank_bp, lengths)
        flank_bed_rows.append([
            row["seqid"],
            str(bed_start(flank_start)),
            str(flank_end),
            f"{label}_plus_{flank_bp}bp",
            "0",
            row["strand"],
        ])

    write_bed(outdir / "qtl_interval.bed", qtl_bed_rows)
    write_bed(outdir / "candidate_genes.bed", gene_bed_rows)
    write_bed(outdir / f"candidate_genes_plus_{flank_bp}bp.bed", flank_bed_rows)

    lasius_loci = [row for row in loci if row["species"] == "Costus_lasius"]
    lasius_gene_bed_rows: list[list[str]] = []
    lasius_flank_bed_rows: list[list[str]] = []
    for row in lasius_loci:
        reference = root / row["reference_fasta"]
        lengths = fasta_lengths(reference.with_suffix(reference.suffix + ".fai"))
        start, end = clamp_interval(row["seqid"], int(row["start"]), int(row["end"]), lengths)
        label = row["target_id"]
        lasius_gene_bed_rows.append([row["seqid"], str(bed_start(start)), str(end), label, "0", row["strand"]])
        flank_start, flank_end = clamp_interval(row["seqid"], start - flank_bp, end + flank_bp, lengths)
        lasius_flank_bed_rows.append([
            row["seqid"],
            str(bed_start(flank_start)),
            str(flank_end),
            f"{label}_plus_{flank_bp}bp",
            "0",
            row["strand"],
        ])

    write_bed(outdir / "candidate_genes_lasius.bed", lasius_gene_bed_rows)
    write_bed(outdir / f"candidate_genes_lasius_plus_{flank_bp}bp.bed", lasius_flank_bed_rows)

    with (outdir / "target_manifest.tsv").open("w", newline="") as handle:
        fieldnames = [
            "target_id",
            "gene_label",
            "function_class",
            "species",
            "seqid",
            "start",
            "end",
            "strand",
            "gene_id",
            "transcript_id",
            "reference_fasta",
            "gff3",
            "confidence",
            "notes",
        ]
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames, extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(loci)

    if args.extract_fasta:
        fasta_out = outdir / "candidate_gene_targets.fa"
        with fasta_out.open("w") as handle:
            for row in loci:
                reference = root / row["reference_fasta"]
                seq = load_fasta_sequence(reference, row["seqid"], int(row["start"]), int(row["end"]))
                header = "|".join([
                    row["target_id"],
                    row["species"],
                    row["seqid"],
                    f"{row['start']}-{row['end']}",
                    row["strand"],
                    row["gene_label"].replace(" ", "_"),
                ])
                handle.write(f">{header}\n{wrap(seq)}\n")

    print(f"Wrote target files to {outdir}", file=sys.stderr)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", default=".", help="Project root.")
    parser.add_argument("--loci", default="config/candidate_loci.tsv")
    parser.add_argument("--qtl", default="config/qtl_intervals.tsv")
    parser.add_argument("--outdir", default="results/targets")
    parser.add_argument("--flank-bp", type=int, default=10000)
    parser.add_argument("--extract-fasta", action="store_true", help="Also extract target FASTA sequences.")
    build(parser.parse_args())


if __name__ == "__main__":
    main()
