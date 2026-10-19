"""Literature harvest via Europe PMC REST API (pilot: rhamnolipid biosynthesis).

Produces a machine-readable corpus (TSV + BibTeX) so that every reference
sequence in the database can be traced back to a publication.

Run:  python scripts/pilot_rhamnolipid/03_fetch_literature.py
"""
from __future__ import annotations

import csv
import pathlib
import sys
import time

import requests

EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"

ROOT = pathlib.Path(__file__).resolve().parents[2]
LIT = ROOT / "literature"
LIT.mkdir(parents=True, exist_ok=True)

QUERIES = {
    "rhamnolipid_biosynthesis": (
        '(rhamnolipid OR rhamnosyltransferase OR "rhlAB" OR "rhlA" OR "rhlB" OR "rhlC")'
        ' AND (biosynthesis OR biosynthetic OR operon OR gene)'
    ),
    "rhamnolipid_MEOR": (
        '(rhamnolipid OR rhamnosyltransferase)'
        ' AND ("enhanced oil recovery" OR MEOR OR "oil recovery")'
    ),
}

FIELDS = [
    "id", "source", "pmid", "pmcid", "doi", "title", "authorString",
    "journalTitle", "pubYear", "citedByCount", "isOpenAccess",
]


def search(query: str, page_size: int = 100, max_pages: int = 10) -> list[dict]:
    hits: list[dict] = []
    cursor = "*"
    for _ in range(max_pages):
        params = {
            "query": query,
            "format": "json",
            "pageSize": page_size,
            "cursorMark": cursor,
            "resultType": "core",
        }
        r = requests.get(EPMC, params=params, timeout=90)
        r.raise_for_status()
        data = r.json()
        batch = data.get("resultList", {}).get("result", [])
        if not batch:
            break
        hits.extend(batch)
        cursor = data.get("nextCursorMark")
        if not cursor or len(batch) < page_size:
            break
        time.sleep(0.5)
    return hits


def main() -> int:
    for label, query in QUERIES.items():
        hits = search(query)
        out = LIT / f"{label}.tsv"
        with out.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=FIELDS, extrasaction="ignore", delimiter="\t")
            w.writeheader()
            for h in hits:
                w.writerow({k: h.get(k, "") for k in FIELDS})

        oa = sum(1 for h in hits if str(h.get("isOpenAccess", "")).upper() == "Y")
        with_doi = sum(1 for h in hits if h.get("doi"))
        years = [int(h["pubYear"]) for h in hits if str(h.get("pubYear", "")).isdigit()]
        print(f"\n=== {label} ===")
        print(f"    hits={len(hits)}  open-access={oa}  with-DOI={with_doi}")
        if years:
            print(f"    year range: {min(years)}-{max(years)}")
        print(f"    saved -> {out.relative_to(ROOT)}")
        print("    sample:")
        for h in hits[:3]:
            print(f"      [{h.get('pubYear')}] {h.get('title','')[:88]}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
