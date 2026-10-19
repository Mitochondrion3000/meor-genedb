"""Look up the correct UniProt reference proteome accessions for the controls.

Run:  python scripts/pilot_rhamnolipid/04b_find_proteomes.py
"""
from __future__ import annotations

import sys

import requests

STREAM = "https://rest.uniprot.org/proteomes/stream"

WANTED = [
    "Pseudomonas aeruginosa PAO1",
    "Pseudomonas aeruginosa",
    "Escherichia coli K-12 MG1655",
]


def main() -> int:
    for term in WANTED:
        r = requests.get(
            STREAM,
            params={
                "query": f'organism_name:"{term}" AND proteome_type:1',
                "format": "tsv",
                "fields": "upid,organism,organism_id,protein_count,busco,proteome_type,reference",
            },
            timeout=120,
        )
        r.raise_for_status()
        lines = r.text.strip().splitlines()
        print(f"\n=== {term} ===  ({len(lines) - 1} reference proteomes)")
        for line in lines[:6]:
            print("   ", line[:150])
    return 0


if __name__ == "__main__":
    sys.exit(main())
