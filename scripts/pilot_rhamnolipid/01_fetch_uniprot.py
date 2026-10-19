"""Download UniProt records for rhamnolipid biosynthesis genes rhlA/rhlB/rhlC.

Saves raw TSV per gene and prints organism distribution so we can separate
bona-fide rhamnosyltransferases from gene-symbol collisions (e.g. the E. coli
ATP-dependent RNA helicase also named rhlB).

Run:  python scripts/pilot_rhamnolipid/01_fetch_uniprot.py
"""
from __future__ import annotations

import collections
import csv
import io
import pathlib
import sys
import time

import requests

STREAM = "https://rest.uniprot.org/uniprotkb/stream"
FIELDS = ",".join(
    [
        "accession",
        "id",
        "reviewed",
        "protein_name",
        "gene_names",
        "organism_name",
        "organism_id",
        "length",
        "sequence",
    ]
)

ROOT = pathlib.Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"
RAW.mkdir(parents=True, exist_ok=True)

GENES = ["rhlA", "rhlB", "rhlC"]


def fetch_all(query: str, attempts: int = 4) -> str:
    """Stream all results as TSV in one request, with retries."""
    params = {"query": query, "format": "tsv", "fields": FIELDS}
    last: Exception | None = None
    for attempt in range(1, attempts + 1):
        try:
            with requests.get(STREAM, params=params, timeout=300, stream=True) as r:
                r.raise_for_status()
                return r.text
        except Exception as exc:  # noqa: BLE001
            last = exc
            wait = 3 * attempt
            print(f"    retry {attempt}/{attempts} after {type(exc).__name__}, wait {wait}s")
            time.sleep(wait)
    raise RuntimeError(f"failed to fetch {query!r}") from last


def main() -> int:
    for gene in GENES:
        query = f"gene:{gene} AND taxonomy_name:Bacteria"
        tsv = fetch_all(query)
        path = RAW / f"uniprot_{gene}.tsv"
        path.write_text(tsv, encoding="utf-8")

        rows = list(csv.DictReader(io.StringIO(tsv), delimiter="\t"))
        orgs = collections.Counter(
            (r.get("Organism") or "?").split(" (")[0] for r in rows
        )
        reviewed = sum(1 for r in rows if r.get("Reviewed") == "reviewed")

        print(f"\n=== {gene} ===  entries={len(rows)}  reviewed={reviewed}")
        print(f"    saved -> {path.relative_to(ROOT)}")
        print("    top organisms:")
        for org, n in orgs.most_common(8):
            print(f"      {n:>5}  {org}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
