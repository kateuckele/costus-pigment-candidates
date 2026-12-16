#!/usr/bin/env python3
"""Summarize heterozygosity at lasius C1 locus across pigment-candidate taxa."""

from __future__ import annotations

import os
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
_DEFAULT_VCF_DIR = REPO_ROOT / "results/variants_pigment_trio/candidate_genes_lasius"

# Trio joint call (lasius + brac + vill). Prefer the csq VCF; for genotype-only
# summaries before csq finishes, set VCF to .../candidate_genes_lasius.filtered.vcf.gz
VCF_DIR = os.environ.get("VCF_DIR", str(_DEFAULT_VCF_DIR))
VCF = os.environ.get("VCF", f"{VCF_DIR}/candidate_genes_lasius.csq.vcf.gz")
# Per-copy GFF intervals (lasius tandem C1); also support a spanning REGION for legacy calls.
REGION_COPY1 = "chrom6:3916602-3919212"  # g18066 / C. lasius copy 1
REGION_COPY2 = "chrom6:3941292-3943932"  # g18067 / C. lasius copy 2
REGION = os.environ.get("REGION", REGION_COPY1)
REGIONS = {
    "lasius_copy1": REGION_COPY1,
    "lasius_copy2": REGION_COPY2,
}

# Samples in the pigment-trio joint VCF (mapped to lasius)
SAMPLES = [
    "SRR18516535",  # C. lasius (2x tandem C1)
    "SRR18516557",  # C. bracteatus (3x C1)
    "SRR18516550",  # C. villosissimus
]
NAMES = {
    "SRR18516535": "lasius",
    "SRR18516557": "brac",
    "SRR18516550": "vill",
}
COPY_N = {
    "lasius": "2x",
    "brac": "3x",
    "vill": "?",
}

PULV_NOTE = "pulv: not in trio WGS VCF (reference genome only)"

# las/brac dimorphic aa states on lasius reference protein
DIMORPHIC_AA = {
    48: "E",
    115: "R",
    122: "N",
    136: "Q",
    154: "H",
    214: "H",
    227: "E",
    228: "T",
    244: "S",
}


def parse_gt(field: str) -> str:
    gt = field.split(":")[0]
    if gt in (".", "./.", ".|."):
        return "missing"
    a1, a2 = gt.replace("|", "/").split("/")
    if a1 == a2 == "0":
        return "hom_ref"
    if a1 != "0" and a2 != "0" and a1 == a2:
        return "hom_alt"
    if a1 != a2:
        return "het"
    return "other"


def parse_ad(field: str) -> tuple[int, int, float | None]:
    parts = field.split(":")
    if len(parts) < 2 or parts[1] == ".":
        return 0, 0, None
    try:
        vals = [int(x) for x in parts[1].split(",")]
    except ValueError:
        return 0, 0, None
    if len(vals) < 2 or sum(vals) == 0:
        return vals[0] if vals else 0, 0, None
    ref, alt = vals[0], vals[1]
    return ref, alt, alt / (ref + alt)


def parse_bcsq(info: str) -> list[dict]:
    m = re.search(r"BCSQ=([^;\t]+)", info)
    if not m:
        return []
    rows = []
    for entry in m.group(1).split(","):
        parts = entry.split("|")
        if len(parts) < 6:
            continue
        aa_field = parts[5]
        aa_pos = None
        if aa_field and aa_field[0].isdigit():
            aa_pos = int(re.match(r"(\d+)", aa_field).group(1))
        rows.append(
            {
                "consequence": parts[0],
                "gene": parts[1],
                "transcript": parts[2],
                "aa_field": aa_field,
                "aa_pos": aa_pos,
            }
        )
    return rows


def label(sample: str) -> str:
    name = NAMES[sample]
    return f"{name} ({COPY_N[name]})"


def summarize_region(region: str, title: str) -> None:
    header = subprocess.check_output(["bcftools", "view", "-h", VCF, "-r", region], text=True)
    sample_cols = header.strip().split("\n")[-1].split("\t")[9:]
    idx = {s: 9 + sample_cols.index(s) for s in SAMPLES}

    body = subprocess.check_output(["bcftools", "view", "-r", region, VCF], text=True)
    lines = [ln for ln in body.splitlines() if not ln.startswith("#")]

    counts = {s: Counter() for s in SAMPLES}
    region_counts = {s: Counter() for s in SAMPLES}
    het_sites = {s: [] for s in SAMPLES}
    coding_rows = []

    for ln in lines:
        cols = ln.split("\t")
        pos, ref, alt = cols[1], cols[3], cols[4]
        bcsq = parse_bcsq(cols[7])
        gts = {s: parse_gt(cols[idx[s]]) for s in SAMPLES}

        for s in SAMPLES:
            counts[s][gts[s]] += 1
            if gts[s] == "het":
                ref_d, alt_d, af = parse_ad(cols[idx[s]])
                het_sites[s].append((pos, ref, alt, ref_d, alt_d, af, bcsq))

        feature = "other"
        if bcsq:
            cons = bcsq[0]["consequence"]
            if cons.startswith("intron"):
                feature = "intron"
            elif cons.startswith(("missense", "synonymous", "stop", "start", "frameshift", "inframe")):
                feature = "coding"
                coding_rows.append((pos, ref, alt, bcsq[0], gts))
            elif cons.startswith(("5_prime", "3_prime", "upstream", "downstream")):
                feature = "regulatory"
        for s in SAMPLES:
            region_counts[s][(feature, gts[s])] += 1

    print(f"=== {title} (pigment trio VCF, {region}) ===")
    print(f"VCF: {VCF}")
    print(PULV_NOTE + ".")
    print(f"Total variant sites: {len(lines)}")
    print(f"{'sample':18} {'called':>6} {'het':>5} {'hom_ref':>7} {'hom_alt':>7} {'missing':>7} {'het/called':>10}")
    for s in SAMPLES:
        c = counts[s]
        called = sum(v for k, v in c.items() if k != "missing")
        het = c["het"]
        frac = het / called if called else 0
        print(
            f"{label(s):18} {called:6d} {het:5d} {c['hom_ref']:7d} {c['hom_alt']:7d} "
            f"{c['missing']:7d} {frac:10.3f}"
        )

    print("\n=== Coding sites only ===")
    coding_counts = {s: Counter() for s in SAMPLES}
    for *_, gts in coding_rows:
        for s in SAMPLES:
            coding_counts[s][gts[s]] += 1
    print(f"{'sample':18} {'called':>6} {'het':>5} {'hom_alt':>7} {'het/called':>10}")
    for s in SAMPLES:
        c = coding_counts[s]
        called = sum(v for k, v in c.items() if k != "missing")
        het = c["het"]
        frac = het / called if called else 0
        print(f"{label(s):18} {called:6d} {het:5d} {c['hom_alt']:7d} {frac:10.3f}")

    print("\n=== Het allele balance ===")
    for s in SAMPLES:
        hets = het_sites[s]
        with_ad = [h for h in hets if h[5] is not None]
        balanced = [h for h in with_ad if 0.25 <= h[5] <= 0.75]
        print(
            f"{label(s):18} het={len(hets):3d} balanced={len(balanced):3d} "
            f"low_alt={sum(1 for h in with_ad if h[5] < 0.25):3d} "
            f"high_alt={sum(1 for h in with_ad if h[5] > 0.75):3d}"
        )

    alt_sites = []
    for ln in lines:
        cols = ln.split("\t")
        gts = {s: parse_gt(cols[idx[s]]) for s in SAMPLES}
        if any(gts[s] in {"het", "hom_alt"} for s in SAMPLES):
            alt_sites.append((cols[1], cols[3], cols[4], parse_bcsq(cols[7]), gts))

    print(f"\n=== Sites with alt in any comparison sample ({len(alt_sites)} sites) ===")
    print(f"{'sample':18} {'het':>5} {'hom_alt':>7} {'hom_ref':>7} {'missing':>7} {'het/called':>10}")
    for s in SAMPLES:
        het = sum(1 for *_, gts in alt_sites if gts[s] == "het")
        hom_alt = sum(1 for *_, gts in alt_sites if gts[s] == "hom_alt")
        hom_ref = sum(1 for *_, gts in alt_sites if gts[s] == "hom_ref")
        missing = sum(1 for *_, gts in alt_sites if gts[s] == "missing")
        called = het + hom_alt + hom_ref
        print(
            f"{label(s):18} {het:5d} {hom_alt:7d} {hom_ref:7d} {missing:7d} "
            f"{het / called if called else 0:10.3f}"
        )

    print("\n=== Het site counts by sample ===")
    for s in SAMPLES:
        if not het_sites[s]:
            print(f"{label(s):18} (none)")
            continue
        print(f"{label(s):18} {len(het_sites[s])} het sites")
        for pos, ref, alt, ref_d, alt_d, af, bcsq in het_sites[s][:8]:
            cons = bcsq[0]["consequence"] if bcsq else "."
            aa = bcsq[0]["aa_field"] if bcsq else "."
            af_s = f"{af:.2f}" if af is not None else "."
            print(f"  {pos} {ref}>{alt} AD={ref_d},{alt_d} AF={af_s} {cons} {aa}")
        if len(het_sites[s]) > 8:
            print(f"  ... +{len(het_sites[s]) - 8} more")

    print("\n=== Dimorphic aa positions ===")
    aa_to_rows: dict[int, list] = defaultdict(list)
    for pos, ref, alt, bcsq, gts in coding_rows:
        if bcsq["aa_pos"] in DIMORPHIC_AA:
            aa_to_rows[bcsq["aa_pos"]].append((pos, ref, alt, bcsq, gts))

    gt_cols = " ".join(f"{NAMES[s]:>5}" for s in SAMPLES)
    for aa_pos in sorted(DIMORPHIC_AA):
        ref_aa = DIMORPHIC_AA[aa_pos]
        rows = aa_to_rows.get(aa_pos, [])
        if not rows:
            print(f"  aa {aa_pos:3d} ({ref_aa}): no segregating variant")
            continue
        for pos, ref, alt, bcsq, gts in rows:
            gt_str = " ".join(f"{gts[s]:>5}" for s in SAMPLES)
            print(f"  aa {aa_pos:3d} {bcsq['aa_field']:>12} {pos} {ref}>{alt}  {gt_cols}\n{'':28}{gt_str}")

    las = "SRR18516535"
    print("\n=== Multi-copy signature: het + lasius hom_ref ===")
    for s in SAMPLES:
        if s == las:
            continue
        sig = [
            (pos, ref, alt, bcsq, gts)
            for pos, ref, alt, bcsq, gts in alt_sites
            if gts[s] == "het" and gts[las] == "hom_ref"
        ]
        print(f"{label(s):18} {len(sig)} sites")
    print()


def main() -> None:
    if not Path(VCF).exists():
        print(f"Missing VCF: {VCF}", file=sys.stderr)
        sys.exit(1)
    summarize_region(REGIONS["lasius_copy1"], "C1 lasius copy 1 (g18066)")
    summarize_region(REGIONS["lasius_copy2"], "C1 lasius copy 2 (g18067)")


if __name__ == "__main__":
    main()
