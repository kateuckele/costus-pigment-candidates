#!/usr/bin/env python3
"""MAFFT alignment + IQ-TREE inference with pulverulentus outgroup."""

from __future__ import annotations

import argparse
import re
import subprocess
from pathlib import Path


def parse_header(hdr: str) -> dict[str, str]:
    parts = hdr.split("|")
    meta = {"seq_id": parts[0]}
    for p in parts[1:]:
        if "=" in p:
            k, v = p.split("=", 1)
            meta[k] = v
        elif p in ("C1", "CHI1", "FLS", "F3primeH"):
            meta["gene"] = p
    meta.setdefault("species", "lasius" if "lasius" in hdr else "unknown")
    meta.setdefault("copy", "ref" if "lasius_reference" in hdr else "1")
    return meta


def sanitize_id(meta: dict[str, str]) -> str:
    sid = meta["seq_id"].replace(".", "_")
    sp = meta["species"]
    copy = meta["copy"]
    # Always retain copyN for multi-copy taxa (incl. lasius tandem C1).
    if copy in ("ref", "lasius_reference"):
        return f"{sid}.{sp}"
    return f"{sid}.{sp}.copy{copy}"


def read_fasta(path: Path) -> list[tuple[str, str, str]]:
    records: list[tuple[str, str, str]] = []
    hdr, chunks = None, []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if hdr is not None:
                records.append((hdr, sanitize_id(parse_header(hdr)), "".join(chunks)))
            hdr, chunks = line[1:], []
        elif line.strip():
            chunks.append(line.strip())
    if hdr is not None:
        records.append((hdr, sanitize_id(parse_header(hdr)), "".join(chunks)))
    return records


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    with path.open("w") as fh:
        for sid, seq in records:
            fh.write(f">{sid}\n")
            for i in range(0, len(seq), 70):
                fh.write(seq[i : i + 70] + "\n")


def run(cmd: list[str], cwd: Path | None = None) -> None:
    print("[RUN]", " ".join(cmd))
    subprocess.run(cmd, check=True, cwd=cwd)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", default="results/alignments+trees")
    ap.add_argument("--pattern", default="*_candidates.fasta")
    ap.add_argument("--mafft", default="~/miniconda3/envs/blast/bin/mafft")
    ap.add_argument("--iqtree", default="~/iqtree-2.3.5-macOS-arm/bin/iqtree2")
    ap.add_argument("--outgroup-species", default="pulverulentus")
    ap.add_argument("--bootstrap", type=int, default=1000)
    args = ap.parse_args()

    import os

    mafft = os.path.expanduser(args.mafft)
    iqtree = os.path.expanduser(args.iqtree)
    indir = Path(args.indir)

    for fasta in sorted(indir.glob(args.pattern)):
        gene = fasta.name.replace("_candidates.fasta", "")
        print(f"\n=== {gene} ===")
        raw = read_fasta(fasta)
        sanitized = [(sid, seq) for _, sid, seq in raw]
        outgroup = [sid for _, sid, seq in raw if parse_header(_)["species"] == args.outgroup_species]

        san_fa = indir / f"{gene}_candidates.sanitized.fa"
        aln_fa = indir / f"{gene}_aligned.fa"
        prefix = indir / f"{gene}_tree"

        write_fasta(san_fa, sanitized)
        proc = subprocess.run([mafft, "--auto", str(san_fa)], capture_output=True, text=True, check=True)
        aln_fa.write_text(proc.stdout)

        og = ",".join(outgroup)
        cmd = [
            iqtree,
            "-s", str(aln_fa),
            "-m", "MFP",
            "-bb", str(args.bootstrap),
            "-nt", "AUTO",
            "-keep-ident",
            "-redo",
            "-o", og,
            "-pre", str(prefix),
        ]
        run(cmd)

        treefile = Path(f"{prefix}.treefile")
        target = indir / f"{gene}_tree.tre"
        if treefile.exists():
            target.write_text(treefile.read_text())
        print(f"[DONE] {aln_fa}")
        print(f"[DONE] {target} (outgroup: {og})")


if __name__ == "__main__":
    main()
