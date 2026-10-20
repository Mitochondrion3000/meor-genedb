"""Build HMM detection models for the surfactin NRPS subunits.

Only genes flagged `cluster_specific = yes` are used. sfp is deliberately
excluded: it is a phosphopantetheinyl transferase shared with the fengycin
and lichenysin pathways, and UniProt even lists Ffp (P9F4F7/Q9F4F7) under
the gene name sfp. A model built on it would fire on any PPTase.

Pipeline per gene: FAMSA alignment -> HMMER profile -> models/pdm/<gene>.hmm

Run:  python scripts/family_surfactin/05_build_models.py
"""
from __future__ import annotations

import csv
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from scripts.common import ascii_stage  # noqa: E402
from scripts.common import hmm as models  # noqa: E402

GENES_TSV = ROOT / "data" / "curated" / "surfactin_genes.tsv"
SEQ_DIR = ROOT / "data" / "curated" / "sequences"
MODEL_DIR = ROOT / "models" / "pdm"
MIN_SEQUENCES = 5


def load_curated() -> dict[str, list[dict]]:
    by_gene: dict[str, list[dict]] = {}
    with GENES_TSV.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("cluster_specific") != "yes":
                continue
            by_gene.setdefault(row["gene_symbol"], []).append(row)
    return by_gene


def sequences_for(gene: str) -> dict[str, str]:
    path = SEQ_DIR / f"{gene}.faa"
    records = models.parse_faa(path)
    return {name.split("|")[0]: seq for name, seq in records}


def main() -> int:
    curated = load_curated()
    MODEL_DIR.mkdir(parents=True, exist_ok=True)

    for gene in sorted(curated):
        rows = curated[gene]
        seqs = sequences_for(gene)
        records: list[tuple[str, str, str]] = []
        for row in rows:
            accession = row["seq_accession"]
            sequence = seqs.get(accession)
            if not sequence:
                print(f"  WARNING: {gene} {accession} missing from {gene}.faa")
                continue
            records.append((accession, row["source_organism"], sequence))

        print(f"\n{gene}: {len(records)} sequence(s)")
        if len(records) < MIN_SEQUENCES:
            print(f"  SKIPPED: fewer than {MIN_SEQUENCES} sequences, HMM would be unreliable")
            continue

        msa_path = SEQ_DIR / f"{gene}.msa.fasta"
        models.build_msa(records, msa_path)
        print(f"  MSA -> {msa_path.relative_to(ROOT)}")

        hmm_path = MODEL_DIR / f"{gene}.hmm"
        nseq, model_length = models.build_hmm(msa_path, hmm_path, name=f"MEOR_{gene}")
        print(f"  HMM -> {hmm_path.relative_to(ROOT)}  nseq={nseq}  match states={model_length}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
