"""Pilot reconnaissance: what rhamnolipid gene data is available in UniProt.

Part of the MEOR-GeneDB pilot (class: biosurfactants).
Run:  python scripts/pilot_rhamnolipid/00_recon_uniprot.py
"""
from __future__ import annotations

import sys

import requests

REST = "https://rest.uniprot.org/uniprotkb/search"

QUERIES = {
    "gene:rhlA": "gene:rhlA",
    "gene:rhlB": "gene:rhlB",
    "gene:rhlC": "gene:rhlC",
    "gene:rhlG": "gene:rhlG",
    "rhlA reviewed": "gene:rhlA AND reviewed:true",
    "rhlB reviewed": "gene:rhlB AND reviewed:true",
    "rhlC reviewed": "gene:rhlC AND reviewed:true",
    "rhlB Bacteria": "gene:rhlB AND taxonomy_name:Bacteria",
    "rhlB Bacteria (not reviewed)": "gene:rhlB AND taxonomy_name:Bacteria AND reviewed:false",
    'name "rhamnosyltransferase"': 'protein_name:"rhamnosyltransferase"',
    'name "rhamnosyltransferase 1"': 'protein_name:"rhamnosyltransferase 1"',
    "rhlA OR rhlB gene name": "(gene:rhlA OR gene:rhlB)",
}


def count(query: str) -> tuple[str, int]:
    r = requests.get(
        REST,
        params={"query": query, "size": 1, "format": "json", "fields": "accession"},
        timeout=60,
    )
    r.raise_for_status()
    return r.headers.get("x-total-results", "?"), r.status_code


def main() -> int:
    print(f"{'query':<34} {'total':>8}  http")
    print("-" * 52)
    for label, q in QUERIES.items():
        try:
            total, status = count(q)
        except Exception as exc:  # noqa: BLE001
            total, status = f"ERR {type(exc).__name__}", 0
        print(f"{label:<34} {str(total):>8}  {status}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
