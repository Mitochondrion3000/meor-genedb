"""Resolve and download two more control proteomes for the GCM demonstration.

Panel design
------------
producer     Bacillus subtilis 168            (already downloaded)
producer     Bacillus amyloliquefaciens FZB42 (surfactin producer)
non-producer Bacillus cereus ATCC 14579       (B. cereus group: no srfA operon)
non-producer Escherichia coli K-12            (already downloaded)

Proteome accessions are NOT hard-coded: the script asks the UniProt proteomes
API for the organism, prints every candidate it found, and downloads the
reference proteome with the most proteins. The chosen accession and the
organism UniProt reports are printed so the choice can be checked.

Run:  python scripts/family_surfactin/04b_fetch_extra_proteomes.py
"""
from __future__ import annotations

import csv
import io
import pathlib
import sys
import time

import requests

PROTEOMES_API = "https://rest.uniprot.org/proteomes/search"
STREAM = "https://rest.uniprot.org/uniprotkb/stream"
ROOT = pathlib.Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"

FIELDS_SEQ = "accession,id,reviewed,protein_name,gene_names,organism_name,organism_id,length,sequence"

TARGETS = {
    # Independent genome: not part of the curated reference set, so detection
    # here is a real transfer test rather than a self-hit.
    "bsiamensis": "Bacillus siamensis",
    # Related but non-producing: the B. cereus group has no srfA operon.
    "bcer": "Bacillus cereus ATCC 14579",
}


def find_proteomes(organism: str) -> list[dict]:
    response = requests.get(
        PROTEOMES_API,
        params={
            # The proteomes API rejects organism_name: queries; free text works.
            "query": organism,
            "fields": "upid,organism,protein_count",
            "format": "tsv",
            "size": 10,
        },
        timeout=120,
    )
    response.raise_for_status()
    lines = response.text.splitlines()
    if not lines:
        return []
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"))) for line in lines[1:]]


def stream_proteome(proteome_id: str, attempts: int = 4) -> str:
    params = {"query": f"proteome:{proteome_id}", "format": "tsv", "fields": FIELDS_SEQ}
    last: Exception | None = None
    for attempt in range(1, attempts + 1):
        try:
            with requests.get(STREAM, params=params, timeout=600, stream=True) as response:
                response.raise_for_status()
                return response.text
        except Exception as exc:  # noqa: BLE001
            last = exc
            wait = 3 * attempt
            print(f"    retry {attempt} ({type(exc).__name__}) in {wait}s")
            time.sleep(wait)
    raise RuntimeError(f"failed: {proteome_id}") from last


def main() -> int:
    for key, organism in TARGETS.items():
        print(f"\n=== {organism} ===")
        candidates = find_proteomes(organism)
        if not candidates:
            print("  no proteome found - check the organism name")
            continue

        for row in candidates[:6]:
            print(
                f"  {row.get('Proteome Id', '?'):<12} "
                f"{row.get('Protein count', '?'):>6} proteins  {row.get('Organism', '?')}"
            )

        def count(row: dict) -> int:
            value = row.get("Protein count", "0")
            return int(value) if value.isdigit() else 0

        # UniProt's own relevance ranking puts the exact strain match first,
        # which is what we want; taking the largest proteome instead could
        # silently pick a different strain.
        chosen = candidates[0]

        proteome_id = chosen["Proteome Id"]
        print(f"  -> chosen: {proteome_id} ({count(chosen)} proteins)")

        tsv = stream_proteome(proteome_id)
        path = RAW / f"proteome_{key}.tsv"
        path.write_text(tsv, encoding="utf-8")

        rows = list(csv.DictReader(io.StringIO(tsv), delimiter="\t"))
        organisms = sorted({(r.get("Organism") or "?").split(" (")[0] for r in rows})
        print(f"  downloaded {len(rows)} proteins -> {path.name}")
        print(f"  UniProt organism: {', '.join(organisms[:3])}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
