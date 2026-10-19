"""Show the raw BacDive evidence behind one organism's condition tag.

Curation aid: prints every growth-temperature, oxygen-tolerance and
halophily observation BacDive holds for a taxon, so a human can check why
the annotator arrived at a given class.

Run:
    python scripts/conditions/inspect_organism.py "Brevifollis gellanilyticus"
    python scripts/conditions/inspect_organism.py Pseudomonas --genus
"""
from __future__ import annotations

import argparse
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from scripts.common import bacdive  # noqa: E402
from scripts.common.physiology import (  # noqa: E402
    halophily_observations,
    oxygen_values,
    temperature_observations,
)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("taxon", help="e.g. 'Brevifollis gellanilyticus' or 'Pseudomonas'")
    parser.add_argument("--genus", action="store_true", help="treat the input as a genus")
    parser.add_argument("--limit", type=int, default=40)
    args = parser.parse_args()

    tokens = args.taxon.split()
    genus = tokens[0]
    species = None if args.genus else (tokens[1] if len(tokens) > 1 else None)

    ids = bacdive.taxon_ids(genus, species)
    print(f"{args.taxon}: {len(ids)} BacDive id(s), fetching {min(len(ids), args.limit)}")
    records = bacdive.fetch(ids[: args.limit])

    for bid, record in records.items():
        taxonomy = record.get("Name and taxonomic classification", {}) or {}
        label = taxonomy.get("species") or taxonomy.get("full scientific name") or "?"
        temps = temperature_observations(record)
        oxy = oxygen_values(record)
        salt = halophily_observations(record)
        if not (temps or oxy or salt):
            continue

        print(f"\n--- BacDive {bid}: {label} ---")
        for obs in temps:
            tag = "optimum" if obs.is_optimum else "growth"
            print(
                f"    temp  {obs.low:>6g}-{obs.high:<6g} "
                f"{'grows' if obs.grows else 'no growth':<10} ({tag})"
            )
        for value in oxy:
            print(f"    O2    {value}")
        for obs in salt:
            tag = "optimum" if obs.is_optimum else "growth"
            print(
                f"    NaCl  {obs.low:>6g}-{obs.high:<6g} % "
                f"{'grows' if obs.grows else 'no growth':<10} ({tag})"
            )
    return 0


if __name__ == "__main__":
    sys.exit(main())
