"""Reconnaissance: which physiology sources can annotate reservoir conditions?

We need, per source organism (and ideally per strain):
    - growth temperature range  -> thermal class
    - NaCl / salinity optimum   -> salinity class
    - oxygen requirement        -> aerobe / anaerobe / facultative

Candidates: BacDive (DSMZ), LPSN, GTDB/NCBI taxonomy, curated genus table.

Run:  python scripts/pilot_rhamnolipid/08_recon_physiology.py
"""
from __future__ import annotations

import sys

import requests

CANDIDATES = [
    ("BacDive api (new)", "https://api.bacdive.dsmz.de/"),
    ("BacDive api taxon", "https://api.bacdive.dsmz.de/taxon/Pseudomonas%20aeruginosa"),
    ("BacDive legacy", "https://bacdive.dsmz.de/api/bacdive/taxon/Pseudomonas%20aeruginosa/"),
    ("LPSN", "https://lpsn.dsmz.de/genus/pseudomonas"),
    ("GTDB api", "https://gtdb-api.ecogenomic.org/taxa/translation?names=Pseudomonas"),
]

HEADERS = {"User-Agent": "MEOR-GeneDB-pilot/0.1 (research)"}


def probe(label: str, url: str) -> None:
    try:
        r = requests.get(url, timeout=25, headers=HEADERS)
        ctype = r.headers.get("content-type", "?")[:40]
        print(f"{label:<22} HTTP {r.status_code}  {ctype:<40} bytes={len(r.content)}")
        if r.status_code == 200 and "json" in ctype:
            print(f"    preview: {r.text[:220]}")
    except Exception as exc:  # noqa: BLE001
        print(f"{label:<22} FAIL {type(exc).__name__}: {str(exc)[:80]}")


def main() -> int:
    for label, url in CANDIDATES:
        probe(label, url)
    return 0


if __name__ == "__main__":
    sys.exit(main())
