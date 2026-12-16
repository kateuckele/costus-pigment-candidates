#!/usr/bin/env python3
"""Build vill C1 protein consensus by applying WGS genotypes to lasius reference protein."""

from __future__ import annotations

import os
import re
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
_DEFAULT_VCF_DIR = REPO_ROOT / "results/variants_pigment_trio/candidate_genes_lasius"

# Trio joint call (lasius + brac + vill) with bcftools csq annotation.
VCF_DIR = os.environ.get("VCF_DIR", str(_DEFAULT_VCF_DIR))
VCF = os.environ.get("VCF", f"{VCF_DIR}/candidate_genes_lasius.csq.vcf.gz")
# Default: lasius C1 copy 1 (g18066). For copy 2 use REGION=chrom6:3941292-3943932.
REGION = os.environ.get("REGION", "chrom6:3916602-3919212")
REGION_COPY1 = "chrom6:3916602-3919212"
REGION_COPY2 = "chrom6:3941292-3943932"
SAMPLE = "SRR18516550"
REF_PROTEIN = "MVKAQTKKATAALNRGAWTPEEDKKLVECVRLHGDHNWRTIPEKAGLERCGKSCRLRWLNYLSPNIKRGNITKDEEELIIRLHNLLGNKWSLIAGRLPGRTDNEIKNYWNAHLSRRALSTNNLNRKLFINSNFSCQPLQVNDTAAVASTLARPLPVRLARRQKSPNRCTASVAAIMAHENDITVPASATLAVGGSGLISATMQLSTPELIDSHHAFNGMAQLIDAHETLDRMAQPLDLADHTNSQIGAGGDGAAEALEKDGKGVLSLDGLDMWLSGWEFDDMDNIIGCELGDELAPWALL"


def parse_gt(field: str) -> tuple[str, str]:
    gt = field.split(":")[0].replace("|", "/")
    if gt in (".", "./."):
        return ".", "."
    return tuple(gt.split("/"))  # type: ignore[return-value]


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
            m_aa = re.match(r"(\d+)", aa_field)
            if m_aa:
                aa_pos = int(m_aa.group(1))
        rows.append({"consequence": parts[0], "aa_field": aa_field, "aa_pos": aa_pos})
    return rows


def alt_residue(aa_field: str) -> str | None:
    if ">" in aa_field:
        return aa_field.split(">")[-1].rstrip("*")[-1:]  # last char of alt state
    if re.fullmatch(r"\d+[A-Z*]", aa_field):
        return aa_field[-1]
    return None


def main() -> None:
    if not Path(VCF).exists():
        print(f"Missing VCF: {VCF}", file=sys.stderr)
        print("Run call_wgs_variants_pigment_trio.sh then run_bcftools_csq_pigment_trio.sh on the cluster.", file=sys.stderr)
        sys.exit(1)

    header = subprocess.check_output(["bcftools", "view", "-h", VCF, "-r", REGION], text=True)
    sample_cols = header.strip().split("\n")[-1].split("\t")[9:]
    sidx = 9 + sample_cols.index(SAMPLE)

    body = subprocess.check_output(["bcftools", "view", "-r", REGION, VCF], text=True)
    prot = list(REF_PROTEIN)
    changes: list[tuple[int, str, str, str]] = []

    for ln in body.splitlines():
        if ln.startswith("#"):
            continue
        cols = ln.split("\t")
        gt1, gt2 = parse_gt(cols[sidx])
        if gt1 == "." or (gt1 == "0" and gt2 == "0"):
            continue
        for row in parse_bcsq(cols[7]):
            if row["aa_pos"] is None:
                continue
            if not row["consequence"].startswith(("missense", "synonymous", "stop", "start")):
                continue
            alt_aa = alt_residue(row["aa_field"])
            if not alt_aa or len(alt_aa) != 1:
                continue
            idx = row["aa_pos"] - 1
            if 0 <= idx < len(prot):
                old = prot[idx]
                prot[idx] = alt_aa
                changes.append((row["aa_pos"], old, alt_aa, row["consequence"]))

    final = "".join(prot)
    print(f"Applied {len(changes)} protein changes from VCF", file=sys.stderr)
    for aa_pos, old, new, cons in sorted(set(changes)):
        print(f"  aa {aa_pos}: {old} -> {new} ({cons})", file=sys.stderr)

    print(">SRR18516550_villosissimus_C1.lasius_consensus|C1|species=villosissimus|source=WGS|copy=1|note=lasius_C1_locus_consensus")
    print(final)


if __name__ == "__main__":
    main()
