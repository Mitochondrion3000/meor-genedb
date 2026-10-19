"""Minimal cached client for the BacDive v2 REST API.

BacDive (https://bacdive.dsmz.de) is the Bacterial Diversity Metadatabase.
Since February 2026 the API needs no registration.

Endpoints used
--------------
    GET /v2/taxon/{genus}/{species?}/{subspecies?}   -> BacDive IDs (100 / page)
    GET /v2/fetch/{id1;id2;...}                       -> full strain records (<=100 ids)

Everything is cached under data/raw/bacdive/ so repeated runs are offline
and the curation is reproducible without hammering the service.

Usage
-----
    from scripts.common import bacdive

    ids = bacdive.taxon_ids("Pseudomonas", "aeruginosa")
    records = bacdive.fetch(ids[:40])          # {bacdive_id: record}
"""
from __future__ import annotations

import hashlib
import json
import pathlib
import time

import requests

BASE = "https://api.bacdive.dsmz.de"
HEADERS = {"User-Agent": "MEOR-GeneDB/0.1 (research; ivan09042005@gmail.com)"}
ROOT = pathlib.Path(__file__).resolve().parents[2]
CACHE = ROOT / "data" / "raw" / "bacdive"

# The API refuses more than 100 ids per fetch call.
FETCH_CHUNK = 100
PAGE_SIZE = 100


class BacDiveError(RuntimeError):
    """Raised when BacDive cannot be reached or returns an unexpected answer."""


def _cache_path(kind: str, key: str) -> pathlib.Path:
    CACHE.mkdir(parents=True, exist_ok=True)
    safe = hashlib.sha1(key.encode("utf-8")).hexdigest()[:16]
    return CACHE / f"{kind}_{safe}.json"


def _get(
    path: str,
    *,
    timeout: int = 90,
    retries: int = 3,
    cache_kind: str | None = None,
) -> dict | None:
    """GET a BacDive path, returning parsed JSON, or None on HTTP 404.

    When `cache_kind` is given the answer is stored under data/raw/bacdive/
    and reused on later runs, so curation is reproducible offline.
    """
    if cache_kind:
        cache_file = _cache_path(cache_kind, path)
        if cache_file.exists():
            return json.loads(cache_file.read_text(encoding="utf-8"))

    url = f"{BASE}/{path.lstrip('/')}"
    last_error = "unknown"

    for attempt in range(1, retries + 1):
        try:
            response = requests.get(url, timeout=timeout, headers=HEADERS)
            if response.status_code == 200:
                payload = response.json()
                if cache_kind:
                    cache_file.write_text(
                        json.dumps(payload, ensure_ascii=False), encoding="utf-8"
                    )
                return payload
            if response.status_code == 404:
                return None
            last_error = f"HTTP {response.status_code}"
        except requests.RequestException as exc:  # network hiccup - retry
            last_error = f"{type(exc).__name__}: {exc}"
        if attempt < retries:
            time.sleep(1.5 * attempt)

    raise BacDiveError(f"{url} failed: {last_error}")


def taxon_ids(
    genus: str,
    species: str | None = None,
    subspecies: str | None = None,
    *,
    max_pages: int = 1,
) -> list[int]:
    """BacDive IDs matching a taxon.

    The taxon name is passed as separate path segments, e.g.
    taxon_ids("Pseudomonas", "aeruginosa") -> /v2/taxon/Pseudomonas/aeruginosa

    Pagination is capped by max_pages (100 ids per page) because a single
    genus can hold thousands of strains and we only need a sample.
    """
    segments = ["v2", "taxon", genus]
    if species:
        segments.append(species)
    if subspecies:
        segments.append(subspecies)

    ids: list[int] = []
    for page in range(1, max_pages + 1):
        path = "/".join(segments) + (f"?page={page}" if page > 1 else "")
        payload = _get(path, cache_kind="taxon")
        if not payload:
            break
        page_ids = [int(i) for i in payload.get("results", [])]
        ids.extend(page_ids)
        if not payload.get("next") or len(page_ids) < PAGE_SIZE:
            break

    return ids


def fetch(ids: list[int], *, offline_ok: bool = True) -> dict[str, dict]:
    """Full BacDive records for the given ids -> {str(bacdive_id): record}.

    Results are cached in chunks of 100 ids. When `offline_ok` is true a
    cached chunk is reused; a network failure on an uncached chunk raises.
    """
    out: dict[str, dict] = {}

    for start in range(0, len(ids), FETCH_CHUNK):
        chunk = [int(i) for i in ids[start : start + FETCH_CHUNK]]
        key = ";".join(str(i) for i in chunk)
        cache_file = _cache_path("fetch", key)

        if cache_file.exists():
            payload = json.loads(cache_file.read_text(encoding="utf-8"))
        else:
            payload = _get(f"v2/fetch/{key}", timeout=180)
            if payload is None:
                continue
            cache_file.write_text(
                json.dumps(payload, ensure_ascii=False), encoding="utf-8"
            )

        results = payload.get("results") or {}
        # The API returns a single object when exactly one id was requested.
        if isinstance(results, dict) and results and not any(
            k.isdigit() for k in results
        ):
            results = {str(chunk[0]): results}
        out.update({str(k): v for k, v in results.items()})

    if not out and ids and not offline_ok:
        raise BacDiveError("no records retrieved")
    return out
