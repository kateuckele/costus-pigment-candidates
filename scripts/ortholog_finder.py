#!/usr/bin/env python3
"""
ortholog_finder.py
------------------
Automate ortholog discovery across Costus genomes:
  1) makeblastdb for each species
  2) blastn for candidate gene FASTAs (from C. lasius)
  3) parse tabular hits, pick best per query per species
  4) extract regions with gffread (-w and -y)

Requires:
  - Python 3.8+
  - PyYAML (pip install pyyaml)
  - External tools in PATH or passed via config:
      makeblastdb, blastn, gffread

Usage:
  python3 ortholog_finder.py --config configs/orthologs.yaml
"""

import os
import sys
import subprocess
import argparse
from pathlib import Path
import yaml
from collections import defaultdict, namedtuple
from math import inf

Hit = namedtuple("Hit", "qseqid sseqid pident length evalue bits sstart send sstrand")

def run(cmd, cwd=None):
    print("[RUN]", " ".join(cmd))
    subprocess.run(cmd, check=True, cwd=cwd)

def ensure_dir(p: Path):
    p.mkdir(parents=True, exist_ok=True)

def parse_blast_table(tsv_path):
    """
    Expect outfmt 6 with fields:
      qseqid sseqid pident length evalue bitscore sstart send sstrand
    """
    hits = []
    with open(tsv_path) as f:
        for line in f:
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                # silently skip malformed rows
                continue
            qseqid, sseqid, pident, length, evalue, bits, sstart, send, sstrand = parts[:9]
            try:
                hits.append(
                    Hit(
                        qseqid=qseqid,
                        sseqid=sseqid,
                        pident=float(pident),
                        length=int(length),
                        evalue=float(evalue),
                        bits=float(bits),
                        sstart=int(sstart),
                        send=int(send),
                        sstrand=sstrand
                    )
                )
            except ValueError:
                # skip if conversion fails
                continue
    return hits

def select_hits(hits, min_pident, min_align_len, max_evalue, mode="best", tandem_max_gap_bp=20000, min_primary_len=None):
    """
    Select hits per query according to mode:
      - "best": single best hit per query (existing behavior)
      - "cluster": cluster passing hits by scaffold & distance; keep 1 best per cluster
      - "all": return every passing hit
    Returns dict: query_id -> list[Hit]
    """
    # Filter
    passing = [h for h in hits
               if h.pident >= min_pident and h.length >= min_align_len and h.evalue <= max_evalue]

    if min_primary_len is not None:
        passing = [h for h in passing if h.length >= min_primary_len]

    by_query = defaultdict(list)
    for h in passing:
        by_query[h.qseqid].append(h)

    out = {}
    for qid, hs in by_query.items():
        if mode == "all":
            out[qid] = sorted(hs, key=hit_key)
            continue

        if mode == "best":
            hs_sorted = sorted(hs, key=hit_key)
            out[qid] = [hs_sorted[0]]
            continue

        # mode == "cluster"
        # group by scaffold
        by_scaf = defaultdict(list)
        for h in hs:
            by_scaf[h.sseqid].append(h)

        picked = []
        for scaf, shs in by_scaf.items():
            # sort by genomic coordinate to enable clustering
            shs_sorted = sorted(shs, key=lambda x: (min(x.sstart, x.send), max(x.sstart, x.send)))
            clusters = cluster_tandem_hits(shs_sorted, tandem_max_gap_bp)
            # pick best representative per cluster
            for cl in clusters:
                best = sorted(cl, key=hit_key)[0]
                picked.append(best)

        # sort the picked loci in a stable, interpretable order
        picked.sort(key=lambda x: (x.sseqid, min(x.sstart, x.send)))
        out[qid] = picked

    return out  # dict[str, list[Hit]]

def safe_region(start, end, pad, chrom_len=None):
    lo = min(start, end) - pad
    hi = max(start, end) + pad
    lo = 1 if lo < 1 else lo
    if chrom_len is not None:
        hi = chrom_len if hi > chrom_len else hi
    return lo, hi

def extract_with_gffread(gffread_cmd, genome_fasta, gff3, chrom, start, end, out_prefix):
    # nucleotide
    nt_out = f"{out_prefix}_transcripts.fa"
    aa_out = f"{out_prefix}_translated.fa"
    region = f"{chrom}:{start}-{end}"

    run([gffread_cmd, "-w", nt_out, "-g", genome_fasta, "-r", region, gff3])
    run([gffread_cmd, "-y", aa_out, "-g", genome_fasta, "-r", region, gff3])
    return nt_out, aa_out
    
def hit_key(h):
    # Sort by (better evalue, higher bits, higher pident, longer)
    return (h.evalue, -h.bits, -h.pident, -h.length)
    
def inter_hit_distance(a, b):
    a_lo, a_hi = min(a.sstart, a.send), max(a.sstart, a.send)
    b_lo, b_hi = min(b.sstart, b.send), max(b.sstart, b.send)
    # distance between intervals (0 if overlapping/touching)
    if b_lo > a_hi:
        return b_lo - a_hi
    if a_lo > b_hi:
        return a_lo - b_hi
    return 0
    
def cluster_tandem_hits(hits, max_gap_bp):
    """
    hits: list[Hit] on the same scaffold (sseqid), pre-filtered and sorted by coordinate
    returns: list[list[Hit]] clusters
    """
    clusters = []
    current = []
    for h in hits:
        if not current:
            current = [h]
            continue
        if inter_hit_distance(current[-1], h) <= max_gap_bp:
            current.append(h)
        else:
            clusters.append(current)
            current = [h]
    if current:
        clusters.append(current)
    return clusters

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True, help="YAML config file")
    args = ap.parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)

    sel_cfg = cfg.get("selection", {}) or {}
    mode = sel_cfg.get("mode", "best").lower()             # "best" | "cluster" | "all"
    tandem_max_gap_bp = int(sel_cfg.get("tandem_max_gap_bp", 20000))
    min_primary_len = sel_cfg.get("min_primary_len", None)
    if min_primary_len is not None:
        min_primary_len = int(min_primary_len)

    blastn_cmd     = os.path.expanduser(cfg.get("tools", {}).get("blastn", "blastn"))
    makeblastdb_cmd= os.path.expanduser(cfg.get("tools", {}).get("makeblastdb", "makeblastdb"))
    gffread_cmd    = os.path.expanduser(cfg.get("tools", {}).get("gffread", "gffread"))

    queries        = cfg["queries"]            # list of FASTA paths for candidate genes (lasius)
    species        = cfg["species"]            # dict of species with genome/gff/db_prefix
    outdir         = Path(cfg.get("outdir", "results/orthologs"))
    ensure_dir(outdir)
    
    # BLAST params
    evalue_thresh  = float(cfg.get("filters", {}).get("max_evalue", 1e-10))
    min_pident     = float(cfg.get("filters", {}).get("min_pident", 50.0))
    min_align_len  = int(cfg.get("filters", {}).get("min_align_len", 100))
    pad_bp         = int(cfg.get("region_padding_bp", 1000))
    keep_tables    = bool(cfg.get("keep_blast_tables", True))

    # 1) makeblastdb for each species
    for sp_name, meta in species.items():
        genome = meta["genome_fasta"]
        db_pref= meta.get("db_prefix", str(Path(genome).with_suffix("")).replace(".fa","").replace(".fna","") + "_db")
        meta["db_prefix"] = db_pref  # store back
        ensure_dir(Path(db_pref).parent if "/" in db_pref else Path("."))

        # create DB if not present (naive check on .nhr file)
        if not Path(db_pref + ".nhr").exists():
            run([makeblastdb_cmd, "-in", genome, "-dbtype", "nucl", "-out", db_pref])
        else:
            print(f"[SKIP] DB exists for {sp_name}: {db_pref}")

    # 2) blastn each query against each species DB
    # outfmt includes sstart/send/sstrand so we can compute regions
    outfmt = "6 qseqid sseqid pident length evalue bitscore sstart send sstrand"
    blast_tables = []

    for qf in queries:
        qname = Path(qf).stem
        for sp_name, meta in species.items():
            db = meta["db_prefix"]
            sp_tag = sp_name.replace(" ", "_")
            tbl = outdir / f"{qname}__vs__{sp_tag}.blast.tsv"
            blast_tables.append((sp_name, qname, tbl))
            run([
                blastn_cmd, "-query", qf, "-db", db,
                "-outfmt", outfmt, "-evalue", str(evalue_thresh),
                "-max_target_seqs", "10", "-num_threads", str(cfg.get("threads", 1)),
                "-out", str(tbl)
            ])

    # 3) pick best hits per query per species and 4) extract with gffread
    summary_rows = []
    for sp_name, qname, tbl_path in blast_tables:
        hits = parse_blast_table(tbl_path)
        selected = select_hits(
            hits, min_pident, min_align_len, evalue_thresh,
            mode=mode, tandem_max_gap_bp=tandem_max_gap_bp, min_primary_len=min_primary_len
        )

        meta = species[sp_name]
        genome = meta["genome_fasta"]
        gff3   = meta["gff3"]

        sp_outdir = outdir / sp_name.replace(" ", "_") / qname
        ensure_dir(sp_outdir)

        if not keep_tables:
            pass

        if len(selected) == 0:
            print(f"[WARN] No passing hits for {qname} in {sp_name}")
            continue

        for qid, hit_list in selected.items():
            for idx, h in enumerate(hit_list, start=1):
                start, end = safe_region(h.sstart, h.send, pad_bp)
                tag = f"{qid}__{h.sseqid}_{start}-{end}"
                if mode != "best":
                    tag = f"{tag}_copy{idx}"
                out_prefix = sp_outdir / tag

                nt_out, aa_out = extract_with_gffread(
                    gffread_cmd=gffread_cmd,
                    genome_fasta=genome,
                    gff3=gff3,
                    chrom=h.sseqid,
                    start=start,
                    end=end,
                    out_prefix=str(out_prefix)
                )
                summary_rows.append({
                    "species": sp_name,
                    "query_id": qid,
                    "subject": h.sseqid,
                    "start": start,
                    "end": end,
                    "strand": h.sstrand,
                    "pident": h.pident,
                    "length": h.length,
                    "evalue": h.evalue,
                    "bitscore": h.bits,
                    "nt_fasta": nt_out,
                    "aa_fasta": aa_out,
                    "blast_table": str(tbl_path),
                    "selection_mode": mode,
                    "cluster_gap_bp": tandem_max_gap_bp if mode == "cluster" else "",
                    "copy_index": idx if mode != "best" else 1
                })

    # Apply optional per-query exclusions (off-synteny paralogs, etc.)
    for filt in cfg.get("summary_filters", []):
        qid = filt.get("query_id")
        if not qid:
            continue
        bad_copies = {str(x) for x in filt.get("exclude_copy_indices", [])}
        bad_subjects = {str(x) for x in filt.get("exclude_subjects", [])}
        if not bad_copies and not bad_subjects:
            continue
        before = len(summary_rows)

        def _keep(row, qid=qid, bad_copies=bad_copies, bad_subjects=bad_subjects):
            if row["query_id"] != qid:
                return True
            if bad_copies and str(row.get("copy_index", "")) in bad_copies:
                return False
            if bad_subjects and str(row.get("subject", "")) in bad_subjects:
                return False
            return True

        summary_rows = [r for r in summary_rows if _keep(r)]
        dropped = before - len(summary_rows)
        if dropped:
            bits = []
            if bad_copies:
                bits.append(f"copies {sorted(bad_copies)}")
            if bad_subjects:
                bits.append(f"subjects {sorted(bad_subjects)}")
            print(f"[FILTER] Dropped {dropped} row(s) for {qid} ({', '.join(bits)})")

    # 5) write a summary TSV
    import csv
    summary_path = outdir / "ortholog_summary.tsv"
    if summary_rows:
        for row in summary_rows:
            row.setdefault("source", "blast")
        keys = list(summary_rows[0].keys())
        if "source" not in keys:
            keys.append("source")
        with open(summary_path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t")
            w.writeheader()
            for row in summary_rows:
                w.writerow(row)
        print(f"[DONE] Summary: {summary_path}")
    else:
        print("[DONE] No hits written; summary not created.")

if __name__ == "__main__":
    main()

