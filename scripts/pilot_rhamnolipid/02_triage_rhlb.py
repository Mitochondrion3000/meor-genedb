"""Triage raw UniProt hits: separate real rhamnosyltransferases from symbol collisions.

Focused on rhlB, where the gene symbol is shared with the E. coli ATP-dependent
RNA helicase RhlB (part of the degradosome) - a real curation hazard.

Run:  python scripts/pilot_rhamnolipid/02_triage_rhlb.py
"""
from __future__ import annotations

import collections
import csv
import io
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"

RHAM = re.compile(r"rhamnosyltransferase|rhamnosyl transferase", re.I)
HELICASE = re.compile(r"helicase", re.I)


def top_names(path: pathlib.Path, n: int = 12) -> None:
    rows = list(csv.DictReader(io.StringIO(path.read_text(encoding="utf-8")), delimiter="\t"))
    names = collections.Counter((r.get("Protein names") or "?") for r in rows)
    print(f"  total={len(rows)}  distinct protein names={len(names)}")
    for name, cnt in names.most_common(n):
        print(f"    {cnt:>5}  {name[:95]}")


def main() -> int:
    for gene in ["rhlA", "rhlB", "rhlC"]:
        path = RAW / f"uniprot_{gene}.tsv"
        rows = list(csv.DictReader(io.StringIO(path.read_text(encoding="utf-8")), delimiter="\t"))
        rham = [r for r in rows if RHAM.search(r.get("Protein names") or "")]
        heli = [r for r in rows if HELICASE.search(r.get("Protein names") or "") and not RHAM.search(r.get("Protein names") or "")]
        print(f"\n=== {gene}: {len(rows)} entries ===")
        print(f"    rhamnosyltransferase-like : {len(rham)}")
        print(f"    helicase-like (collision) : {len(heli)}")
        print("    top protein names:")
        names = collections.Counter((r.get("Protein names") or "?") for r in rows)
        for name, cnt in names.most_common(6):
            print(f"      {cnt:>5}  {name[:95]}")

    print("\n" + "=" * 70)
    print("Focus: rhlB - organisms of the 'real' rhamnosyltransferase hits")
    path = RAW / "uniprot_rhlB.tsv"
    rows = list(csv.DictReader(io.StringIO(path.read_text(encoding="utf-8")), delimiter="\t"))
    rham = [r for r in rows if RHAM.search(r.get("Protein names") or "")]
    orgs = collections.Counter((r.get("Organism") or "?").split(" (")[0] for r in rham)
    print(f"  real hits: {len(rham)}")
    for org, cnt in orgs.most_common(20):
        print(f"    {cnt:>5}  {org}")

    print("\n  examples of the collision (helicase):")
    heli = [r for r in rows if HELICASE.search(r.get("Protein names") or "") and not RHAM.search(r.get("Protein names") or "")]
    for r in heli[:5]:
        print(f"    {r.get('Entry'):<10} {r.get('Organism','')[:40]:<42} {r.get('Protein names','')[:55]} len={r.get('Length')}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
