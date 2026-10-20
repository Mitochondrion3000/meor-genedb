"""Assemble the master reference table from the per-family tables.

The master table `data/curated/meor_genes.tsv` is not edited by hand and is
not written by any single family script. It is assembled here from:

    data/curated/rhamnolipid_genes.tsv   (family 1, already in master schema)
    data/curated/surfactin_genes.tsv     (family 2, own provenance schema)

Why this exists
---------------
The rhamnolipid diagnostics script used to write the master table directly.
Once a second family existed, re-running it would silently delete the
surfactin rows. Family scripts now write only their own table, and this
script is the single place where the master is built.

Condition columns are deliberately blanked here: they are filled from
organisms.tsv by scripts/conditions/apply_to_master.py, so a stale tag can
never survive a rebuild.

Run:
    python scripts/curated/build_master.py
    python scripts/conditions/annotate_organisms.py
    python scripts/conditions/apply_to_master.py
"""
from __future__ import annotations

import csv
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
CURATED = ROOT / "data" / "curated"
RHAMNOLIPID = CURATED / "rhamnolipid_genes.tsv"
SURFACTIN = CURATED / "surfactin_genes.tsv"
ORGANISMS = CURATED / "organisms.tsv"
MASTER = CURATED / "meor_genes.tsv"

COLUMNS = [
    "gene_id",
    "gene_symbol",
    "gene_family",
    "metabolite_class",
    "product",
    "meor_mechanism",
    "source_organism",
    "reservoir_conditions",
    "conditions_confidence",
    "seq_accession",
    "seq_db",
    "seq_length_aa",
    "evidence_type",
    "evidence_strength",
    "ref_pmid",
    "model_type",
    "curator",
    "curation_date",
    "confidence",
]

CURATION_DATE = "2026-10-20"


def read_tsv(path: pathlib.Path) -> list[dict]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def rhamnolipid_rows(existing: dict[str, str]) -> list[dict]:
    rows = []
    for row in read_tsv(RHAMNOLIPID):
        key = (row["gene_symbol"], row["seq_accession"])
        rows.append(
            {
                "gene_id": existing.get(f"{key[0]}|{key[1]}", ""),
                "gene_symbol": row["gene_symbol"],
                "gene_family": row["gene_family"],
                "metabolite_class": row["metabolite_class"],
                "product": row["product"],
                "meor_mechanism": row["meor_mechanism"],
                "source_organism": row["source_organism"],
                "reservoir_conditions": "",
                "conditions_confidence": "",
                "seq_accession": row["seq_accession"],
                "seq_db": row["seq_db"],
                "seq_length_aa": row["seq_length_aa"],
                "evidence_type": row["evidence_type"],
                "evidence_strength": row["evidence_strength"],
                "ref_pmid": row.get("ref_pmid", ""),
                "model_type": row["model_type"],
                "curator": row["curator"],
                "curation_date": row["curation_date"],
                "confidence": row["confidence"],
            }
        )
    return rows


def surfactin_rows() -> list[dict]:
    rows = []
    for index, row in enumerate(read_tsv(SURFACTIN), start=1):
        reviewed = row.get("uniprot_reviewed") == "reviewed"
        specific = row.get("cluster_specific") == "yes"
        rows.append(
            {
                "gene_id": f"MEOR:002{index:03d}",
                "gene_symbol": row["gene_symbol"],
                "gene_family": row["gene_family"],
                "metabolite_class": row["metabolite_class"],
                "product": row["product"],
                "meor_mechanism": "IFT_reduction",
                "source_organism": row["source_organism"],
                "reservoir_conditions": "",
                "conditions_confidence": "",
                "seq_accession": row["seq_accession"],
                "seq_db": "UniProtKB",
                "seq_length_aa": row["seq_length_aa"],
                # sfp has no discriminative model: recorded, not detectable.
                "evidence_type": "homology" if specific else "context_only",
                "evidence_strength": "4" if reviewed else ("3" if specific else "2"),
                "ref_pmid": "",
                "model_type": "PDM" if specific else "none",
                "curator": "auto+pending_review",
                "curation_date": CURATION_DATE,
                "confidence": "high" if reviewed else ("medium" if specific else "low"),
            }
        )
    return rows


def main() -> int:
    existing: dict[str, str] = {}
    if MASTER.exists():
        for row in read_tsv(MASTER):
            existing[f"{row['gene_symbol']}|{row['seq_accession']}"] = row["gene_id"]

    rows = rhamnolipid_rows(existing)
    missing = [r for r in rows if not r["gene_id"]]
    for index, row in enumerate(missing, start=1):
        row["gene_id"] = f"MEOR:001{index:03d}"

    rows.extend(surfactin_rows())

    with MASTER.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    by_gene: dict[str, int] = {}
    for row in rows:
        by_gene[row["gene_symbol"]] = by_gene.get(row["gene_symbol"], 0) + 1

    print(f"assembled {len(rows)} row(s) -> {MASTER.relative_to(ROOT)}")
    for gene, count in sorted(by_gene.items()):
        print(f"  {gene:<7} {count}")

    # Organisms that need condition tags before the master is complete.
    tagged = {row["organism"] for row in read_tsv(ORGANISMS)} if ORGANISMS.exists() else set()
    missing_orgs = sorted({r["source_organism"] for r in rows} - tagged)
    if missing_orgs:
        print(f"\n{len(missing_orgs)} organism(s) not yet in organisms.tsv:")
        for organism in missing_orgs:
            print(f"  {organism}")
        print("\nrun scripts/conditions/annotate_organisms.py next")
    return 0


if __name__ == "__main__":
    sys.exit(main())
