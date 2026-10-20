"""Download UniProt records for the surfactin biosynthesis operon (srfA).

Surfactin is a cyclic lipopeptide made by a non-ribosomal peptide synthetase
(NRPS). The srfA operon encodes four subunits plus the PPTase that activates
them, and the entire cluster is the classic test case for gene-cluster
detection (GCM), which CARD/RGI cannot do at all.

Genes fetched:
    srfAA  subunit 1 (Glu/Leu)      srfAC  subunit 3 (Leu/Val/Asp)
    srfAB  subunit 2 (Leu/Val)      srfAD  subunit 4 (thioesterase)
    sfp    4'-phosphopantetheinyl transferase, required for activity

Nothing is assumed about accessions: the script asks UniProt for every
record carrying the gene symbol and lets us triage afterwards, exactly like
the rhamnolipid pilot did (where the same approach exposed a 99 % symbol
collision for rhlB).

Run:  python scripts/family_surfactin/01_fetch_uniprot.py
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
RAW = ROOT / "data" / "raw" / "surfactin"
RAW.mkdir(parents=True, exist_ok=True)

GENES = ["srfAA", "srfAB", "srfAC", "srfAD", "sfp"]


def fetch_all(query: str, attempts: int = 4) -> str:
    """Stream all results as TSV in one request, with retries."""
    params = {"query": query, "format": "tsv", "fields": FIELDS}
    last: Exception | None = None
    for attempt in range(1, attempts + 1):
        try:
            with requests.get(STREAM, params=params, timeout=300, stream=True) as response:
                response.raise_for_status()
                return response.text
        except Exception as exc:  # noqa: BLE001
            last = exc
            wait = 3 * attempt
            print(f"    retry {attempt}/{attempts} after {type(exc).__name__}, wait {wait}s")
            time.sleep(wait)
    raise RuntimeError(f"failed to fetch {query!r}") from last


def main() -> int:
    for gene in GENES:
        # Search all of Bacteria on purpose: we want to see symbol collisions,
        # not hide them. The triage script separates the real NRPS subunits.
        query = f"gene:{gene} AND taxonomy_name:Bacteria"
        tsv = fetch_all(query)
        path = RAW / f"uniprot_{gene}.tsv"
        path.write_text(tsv, encoding="utf-8")

        rows = list(csv.DictReader(io.StringIO(tsv), delimiter="\t"))
        orgs = collections.Counter((r.get("Organism") or "?").split(" (")[0] for r in rows)
        reviewed = sum(1 for r in rows if r.get("Reviewed") == "reviewed")

        print(f"\n=== {gene} ===  entries={len(rows)}  reviewed={reviewed}")
        print(f"    saved -> {path.relative_to(ROOT)}")
        print("    top organisms:")
        for org, count in orgs.most_common(6):
            print(f"      {count:>5}  {org}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
