"""Download the control proteomes for surfactin validation.

Positive control : Bacillus subtilis subsp. subtilis str. 168 (UP000001570)
                   the strain the srfA operon is defined in.
Negative control : Escherichia coli K-12 MG1655 (UP000000625)
                   no NRPS, no surfactin.

The script prints the organism UniProt actually returned for each proteome
accession, so the mapping can be checked rather than assumed.

Run:  python scripts/family_surfactin/04_fetch_proteomes.py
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

FIELDS = "accession,id,reviewed,protein_name,gene_names,organism_name,organism_id,length,sequence"

PROTEOMES = {
    "bsub168": ("UP000001570", "Bacillus subtilis 168 (surfactin producer)"),
    "k12": ("UP000000625", "Escherichia coli K-12 MG1655 (non-producer)"),
}


def stream(query: str, attempts: int = 4) -> str:
    params = {"query": query, "format": "tsv", "fields": FIELDS}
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
    raise RuntimeError(f"failed: {query!r}") from last


def main() -> int:
    for key, (proteome_id, label) in PROTEOMES.items():
        tsv = stream(f"proteome:{proteome_id}")
        path = RAW / f"proteome_{key}.tsv"
        path.write_text(tsv, encoding="utf-8")

        rows = list(csv.DictReader(io.StringIO(tsv), delimiter="\t"))
        organisms = sorted({(r.get("Organism") or "?").split(" (")[0] for r in rows})
        print(f"{key:<8} {proteome_id}  proteins={len(rows):>5}  -> {path.name}")
        print(f"         label    : {label}")
        print(f"         returned : {', '.join(organisms[:3])}")

        if len(organisms) != 1:
            print("         WARNING: more than one organism in this proteome")

    return 0


if __name__ == "__main__":
    sys.exit(main())
