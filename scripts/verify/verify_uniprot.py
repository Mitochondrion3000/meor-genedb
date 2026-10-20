"""Audit every reference sequence against the live UniProt API.

Purpose
-------
Nothing in the curated table is taken on trust. This script re-downloads
each accession from UniProt and compares what the database says the record
is with what our master table claims it is:

    - does the accession exist?
    - is the organism the one we recorded?
    - is the protein length the one we recorded?
    - does the gene symbol / product description match UniProt's annotation?

Outputs
-------
    data/raw/uniprot_verify.tsv        raw UniProt answer (audit trail)
    data/curated/sequence_provenance.tsv  our record + UniProt facts + verdict

Every row carries a clickable UniProt URL, so any claim can be checked by
hand in a browser.

Run:
    python scripts/verify/verify_uniprot.py
    python scripts/verify/verify_uniprot.py --offline    # reuse cached answer
"""
from __future__ import annotations

import argparse
import csv
import pathlib
import re
import sys

import requests

ROOT = pathlib.Path(__file__).resolve().parents[2]
MASTER_PATH = ROOT / "data" / "curated" / "meor_genes.tsv"
RAW_PATH = ROOT / "data" / "raw" / "uniprot_verify.tsv"
OUT_PATH = ROOT / "data" / "curated" / "sequence_provenance.tsv"

API = "https://rest.uniprot.org/uniprotkb/search"
FIELDS = [
    "accession",
    "id",
    "reviewed",
    "protein_name",
    "gene_names",
    "organism_name",
    "length",
    "ec",
    "xref_pfam",
    "lineage",
    "keyword",
]
BATCH = 40
HEADERS = {
    "User-Agent": "MEOR-GeneDB/0.1 (research; ivan09042005@gmail.com)",
    "Accept": "text/plain",
}

_STOPWORDS = {"the", "and", "for", "with", "from", "type", "protein", "putative"}


def read_master() -> list[dict]:
    with MASTER_PATH.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def fetch_accessions(accessions: list[str]) -> tuple[list[str], dict[str, dict]]:
    """Return (UniProt's own column names, records keyed by accession)."""
    query = " OR ".join(f"accession:{acc}" for acc in accessions)
    response = requests.get(
        API,
        params={
            "query": query,
            "fields": ",".join(FIELDS),
            "format": "tsv",
            "size": len(accessions),
        },
        headers=HEADERS,
        timeout=120,
    )
    response.raise_for_status()

    lines = response.text.splitlines()
    if not lines:
        return [], {}

    header = lines[0].split("\t")
    records: dict[str, dict] = {}
    for line in lines[1:]:
        cells = line.split("\t")
        row = dict(zip(header, cells))
        if row.get("Entry"):
            records[row["Entry"]] = row
    return header, records


def tokens(text: str) -> set[str]:
    return {t for t in re.split(r"[^a-z0-9]+", (text or "").lower()) if len(t) > 2}


def organism_matches(expected: str, actual: str) -> bool:
    """Compare the binomial only; UniProt adds strain designations."""
    exp = expected.lower().split()[:2]
    act = actual.lower().split()[:2]
    return exp == act


def significance_cut(text: str) -> set[str]:
    """Words worth comparing between our product name and UniProt's."""
    return {t for t in tokens(text) if len(t) > 4 and t not in _STOPWORDS}


def verdict_for(row: dict, uniprot: dict | None) -> tuple[str, list[str]]:
    if uniprot is None:
        return "NOT_FOUND", ["accession not returned by UniProt"]

    problems: list[str] = []

    actual_organism = uniprot.get("Organism", "")
    if not organism_matches(row["source_organism"], actual_organism):
        problems.append(f"organism: expected {row['source_organism']!r}, got {actual_organism!r}")

    actual_length = uniprot.get("Length", "")
    if actual_length and actual_length != str(row["seq_length_aa"]):
        problems.append(f"length: expected {row['seq_length_aa']}, got {actual_length}")

    gene_names = tokens(uniprot.get("Gene Names", ""))
    symbol_ok = row["gene_symbol"].lower() in gene_names

    product_words = significance_cut(row["product"])
    uniprot_words = significance_cut(uniprot.get("Protein names", ""))
    shared = product_words & uniprot_words
    product_ok = bool(shared)

    if not (symbol_ok or product_ok):
        problems.append(
            "annotation: neither gene symbol nor product keywords appear in UniProt "
            f"(symbol={row['gene_symbol']!r}, product={row['product']!r})"
        )

    if problems:
        return "MISMATCH", problems
    return "CONFIRMED", []


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offline", action="store_true", help="reuse data/raw/uniprot_verify.tsv")
    args = parser.parse_args()

    rows = read_master()
    accessions = sorted({r["seq_accession"] for r in rows})
    print(f"auditing {len(rows)} row(s), {len(accessions)} unique accession(s)")

    if args.offline and RAW_PATH.exists():
        print(f"offline: reusing {RAW_PATH.relative_to(ROOT)}")
        text = RAW_PATH.read_text(encoding="utf-8")
        lines = text.splitlines()
        header = lines[0].split("\t")
        raw = {}
        for line in lines[1:]:
            cells = line.split("\t")
            rec = dict(zip(header, cells))
            if rec.get("Entry"):
                raw[rec["Entry"]] = rec
    else:
        raw = {}
        header: list[str] = ["Entry"] + FIELDS
        for start in range(0, len(accessions), BATCH):
            chunk = accessions[start : start + BATCH]
            print(f"  fetching {start + 1}-{start + len(chunk)} of {len(accessions)}")
            header, records = fetch_accessions(chunk)
            raw.update(records)
        RAW_PATH.parent.mkdir(parents=True, exist_ok=True)
        with RAW_PATH.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=header, delimiter="\t", extrasaction="ignore")
            writer.writeheader()
            for acc in accessions:
                writer.writerow(raw.get(acc, {"Entry": acc}))

    out_rows = []
    counts = {"CONFIRMED": 0, "MISMATCH": 0, "NOT_FOUND": 0}

    for row in rows:
        acc = row["seq_accession"]
        uniprot = raw.get(acc)
        verdict, problems = verdict_for(row, uniprot)
        counts[verdict] += 1

        out_rows.append(
            {
                "gene_id": row["gene_id"],
                "gene_symbol": row["gene_symbol"],
                "claim_organism": row["source_organism"],
                "claim_length_aa": row["seq_length_aa"],
                "claim_product": row["product"],
                "accession": acc,
                "uniprot_url": f"https://www.uniprot.org/uniprotkb/{acc}/entry",
                "uniprot_protein_name": (uniprot or {}).get("Protein names", ""),
                "uniprot_gene_names": (uniprot or {}).get("Gene Names", ""),
                "uniprot_organism": (uniprot or {}).get("Organism", ""),
                "uniprot_length_aa": (uniprot or {}).get("Length", ""),
                "uniprot_reviewed": (uniprot or {}).get("Reviewed", ""),
                "verdict": verdict,
                "problems": "; ".join(problems),
            }
        )

    columns = list(out_rows[0].keys())
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    with OUT_PATH.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        writer.writerows(out_rows)

    print()
    for verdict, count in counts.items():
        print(f"  {verdict:<10} {count}")
    print(f"\nwrote {OUT_PATH.relative_to(ROOT)}")

    if counts["MISMATCH"] or counts["NOT_FOUND"]:
        print("\nrows needing attention:")
        for row in out_rows:
            if row["verdict"] != "CONFIRMED":
                print(f"  {row['gene_id']} {row['gene_symbol']:<5} {row['accession']:<12} {row['problems']}")

    return 0 if not (counts["MISMATCH"] or counts["NOT_FOUND"]) else 1


if __name__ == "__main__":
    sys.exit(main())
