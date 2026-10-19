"""Copy the condition tags from organisms.tsv into the gene master table.

The master table stays gene-centric: one row per reference sequence, with a
compact condition tag and a pointer to the organism record that explains it.
The full evidence lives in data/curated/organisms.tsv, keyed by organism.

Columns added (or refreshed) right after `source_organism`:

    reservoir_conditions   "mesophile|halotolerant|aerobe"  (- for unknown axes)
    conditions_confidence  high | medium | low

Run:
    python scripts/conditions/apply_to_master.py
    python scripts/conditions/apply_to_master.py --check   # verify only
"""
from __future__ import annotations

import argparse
import csv
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
MASTER_PATH = ROOT / "data" / "curated" / "meor_genes.tsv"
ORGANISMS_PATH = ROOT / "data" / "curated" / "organisms.tsv"

ADDED_COLUMNS = ["reservoir_conditions", "conditions_confidence"]


def load_conditions() -> dict[str, dict]:
    with ORGANISMS_PATH.open(encoding="utf-8", newline="") as handle:
        return {row["organism"]: row for row in csv.DictReader(handle, delimiter="\t")}


def tag_for(row: dict) -> str:
    axes = [
        (row.get("thermal_class") or "").strip() or "-",
        (row.get("salinity_class") or "").strip() or "-",
        (row.get("oxygen_class") or "").strip() or "-",
    ]
    return "|".join(axes)


def read_master() -> tuple[list[str], list[dict]]:
    with MASTER_PATH.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader.fieldnames or []), list(reader)


def write_master(fieldnames: list[str], rows: list[dict]) -> None:
    with MASTER_PATH.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="report problems, change nothing")
    args = parser.parse_args()

    conditions = load_conditions()
    fieldnames, rows = read_master()

    missing = sorted({r["source_organism"] for r in rows if r["source_organism"] not in conditions})
    if missing:
        print(f"organisms without a condition record ({len(missing)}):")
        for name in missing:
            print(f"  - {name}")

    if args.check:
        print(f"\nchecked {len(rows)} gene row(s); {len(missing)} unresolved")
        return 1 if missing else 0

    ordered = [c for c in fieldnames if c not in ADDED_COLUMNS]
    anchor = ordered.index("source_organism") + 1
    ordered[anchor:anchor] = ADDED_COLUMNS

    for row in rows:
        record = conditions.get(row["source_organism"])
        row["reservoir_conditions"] = tag_for(record) if record else "-|-|-"
        row["conditions_confidence"] = (record or {}).get("confidence", "low")

    write_master(ordered, rows)
    print(f"updated {MASTER_PATH.relative_to(ROOT)} ({len(rows)} row(s))")
    print(f"  columns: {', '.join(ADDED_COLUMNS)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
