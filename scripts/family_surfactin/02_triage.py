"""Triage the surfactin UniProt hits: real NRPS subunits vs symbol collisions.

The gene symbols srfAA-srfAD are not unique across Bacteria, so a naive
`gene:` search returns unrelated proteins. This script separates them and
prints the evidence, so the curated set can be justified line by line.

Run:  python scripts/family_surfactin/02_triage.py
"""
from __future__ import annotations

import collections
import csv
import io
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw" / "surfactin"

# A record is accepted as a surfactin-biosynthesis protein only if its
# UniProt protein name says so. Gene symbol alone is never sufficient.
SURFACTIN = re.compile(r"surfactin", re.I)
PPTASE = re.compile(r"phosphopantetheinyl\s*transferase|phosphopantetheine", re.I)

ACCEPT = {
    "srfAA": SURFACTIN,
    "srfAB": SURFACTIN,
    "srfAC": SURFACTIN,
    "srfAD": SURFACTIN,
    "sfp": PPTASE,
}


def rows_for(gene: str) -> list[dict]:
    path = RAW / f"uniprot_{gene}.tsv"
    text = path.read_text(encoding="utf-8")
    return list(csv.DictReader(io.StringIO(text), delimiter="\t"))


def main() -> int:
    for gene in ["srfAA", "srfAB", "srfAC", "srfAD", "sfp"]:
        rows = rows_for(gene)
        pattern = ACCEPT[gene]
        accepted = [r for r in rows if pattern.search(r.get("Protein names") or "")]
        rejected = [r for r in rows if not pattern.search(r.get("Protein names") or "")]

        print(f"\n{'=' * 78}\n{gene}: {len(rows)} entries -> {len(accepted)} accepted, {len(rejected)} rejected")
        print(f"{'=' * 78}")

        print("  accepted protein names:")
        for name, count in collections.Counter(
            (r.get("Protein names") or "?") for r in accepted
        ).most_common(6):
            print(f"    {count:>4}  {name[:88]}")

        print("  accepted organisms:")
        for org, count in collections.Counter(
            (r.get("Organism") or "?").split(" (")[0] for r in accepted
        ).most_common(10):
            print(f"    {count:>4}  {org}")

        print("  reviewed accepted entries:")
        for r in accepted:
            if r.get("Reviewed") == "reviewed":
                print(
                    f"    {r.get('Entry'):<10} {r.get('Gene Names'):<22} "
                    f"{(r.get('Organism') or '')[:44]:<46} len={r.get('Length')}"
                )

        print("  examples of rejected (symbol collision):")
        for r in rejected[:4]:
            print(
                f"    {r.get('Entry'):<10} {(r.get('Protein names') or '')[:58]:<60} "
                f"{(r.get('Organism') or '')[:30]}"
            )

    return 0


if __name__ == "__main__":
    sys.exit(main())
