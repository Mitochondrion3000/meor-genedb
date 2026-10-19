"""Download control proteomes and expand the curated rhamnosyltransferase reference set.

Positive control : Pseudomonas aeruginosa PAO1 (UP000002485) - produces rhamnolipids.
Negative control : Escherichia coli K-12 MG1655 (UP000000625) - does not.

Also pulls a broader set of candidate rhamnosyltransferases for family expansion.

Run:  python scripts/pilot_rhamnolipid/04_fetch_proteomes.py
"""
from __future__ import annotations

import csv
import io
import pathlib
import sys
import time

import requests

STREAM = "https://rest.uniprot.org/uniprotkb/stream"
ROOT = pathlib.Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"
RAW.mkdir(parents=True, exist_ok=True)

FIELDS_PROT = "accession,id,reviewed,protein_name,gene_names,organism_name,organism_id,length,sequence"

PROTEOMES = {
    "pao1": ("UP000002438", "Pseudomonas aeruginosa PAO1 (rhamnolipid producer)"),
    "k12": ("UP000000625", "Escherichia coli K-12 MG1655 (non-producer)"),
}

EXPANSION_QUERIES = {
    "rhamnosyltransferase_pseudomonadota": (
        'protein_name:"rhamnosyltransferase" AND taxonomy_name:Pseudomonadota'
    ),
    "rhamnosyltransferase_1": 'protein_name:"rhamnosyltransferase 1"',
}


def stream(query: str, fields: str, attempts: int = 4) -> str:
    params = {"query": query, "format": "tsv", "fields": fields}
    last: Exception | None = None
    for attempt in range(1, attempts + 1):
        try:
            with requests.get(STREAM, params=params, timeout=600, stream=True) as r:
                r.raise_for_status()
                return r.text
        except Exception as exc:  # noqa: BLE001
            last = exc
            wait = 3 * attempt
            print(f"    retry {attempt} ({type(exc).__name__}) in {wait}s")
            time.sleep(wait)
    raise RuntimeError(f"failed: {query!r}") from last


def nrows(tsv: str) -> int:
    return max(0, len(list(csv.DictReader(io.StringIO(tsv), delimiter="\t"))))


def main() -> int:
    for key, (upid, label) in PROTEOMES.items():
        query = f"proteome:{upid}"
        tsv = stream(query, FIELDS_PROT)
        path = RAW / f"proteome_{key}.tsv"
        path.write_text(tsv, encoding="utf-8")
        print(f"{key:<6} {label:<48} proteins={nrows(tsv):>6} -> {path.name}")

    for key, query in EXPANSION_QUERIES.items():
        tsv = stream(query, FIELDS_PROT)
        path = RAW / f"expand_{key}.tsv"
        path.write_text(tsv, encoding="utf-8")
        print(f"{key:<45} hits={nrows(tsv):>6} -> {path.name}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
