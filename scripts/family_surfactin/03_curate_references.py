"""Curate the surfactin reference set from the triaged UniProt hits.

Selection is rule-based and every rule is reported, so the set can be
re-derived and checked. There is no manual accession picking: if a record is
in the output, the raw UniProt file plus these rules explain why.

Rules, applied per gene:
  R1  protein name must mention surfactin
      (for sfp: a phosphopantetheinyl transferase - see the caveat below)
  R1b genus must be Bacillus
      The srfA operon is defined in Bacillus subtilis. UniProt also carries
      "Surfactin synthase subunit" records from Photorhabdus, Streptomyces,
      Vibrio and others, but every one of them is an unreviewed automated
      NRPS annotation - the only reviewed entries for these genes are the
      B. subtilis 168 ones. Using them as references would teach the model
      to call any NRPS a surfactin synthase, so they are excluded and the
      count is reported.
  R2  full-length protein: length within +/- 25 % of the reviewed reference
      (fragments and single NRPS modules are dropped)
  R3  no more than 1 % unknown residues (X) in the sequence
  R4  exact duplicate sequences collapsed; one record kept, with the note

Caveat that falls out of the data: sfp is a 4'-phosphopantetheinyl
transferase, an enzyme family shared by many secondary-metabolite pathways.
261 UniProt records match it across dozens of genera. sfp is therefore NOT
specific to surfactin and must not be used alone as a cluster marker - the
discriminative evidence comes from srfAA-srfAD.

Run:  python scripts/family_surfactin/03_curate_references.py
"""
from __future__ import annotations

import collections
import csv
import io
import pathlib
import re
import statistics
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw" / "surfactin"
SEQ_DIR = ROOT / "data" / "curated" / "sequences"
OUT_PATH = ROOT / "data" / "curated" / "surfactin_genes.tsv"

SURFACTIN = re.compile(r"surfactin", re.I)
PPTASE = re.compile(r"phosphopantetheinyl\s*transferase|phosphopantetheine", re.I)

LENGTH_TOLERANCE = 0.25
MAX_UNKNOWN_FRACTION = 0.01

GENE_CONFIG = {
    "srfAA": {
        "pattern": SURFACTIN,
        "family": "surfactin_NRPS_subunit_1",
        "product": "Surfactin synthase subunit 1 (NRPS)",
        "specific": True,
    },
    "srfAB": {
        "pattern": SURFACTIN,
        "family": "surfactin_NRPS_subunit_2",
        "product": "Surfactin synthase subunit 2 (NRPS)",
        "specific": True,
    },
    "srfAC": {
        "pattern": SURFACTIN,
        "family": "surfactin_NRPS_subunit_3",
        "product": "Surfactin synthase subunit 3 (NRPS)",
        "specific": True,
    },
    "srfAD": {
        "pattern": SURFACTIN,
        "family": "surfactin_thioesterase",
        "product": "Surfactin synthase thioesterase subunit",
        "specific": True,
    },
    "sfp": {
        "pattern": PPTASE,
        "family": "phosphopantetheinyl_transferase",
        "product": "4'-phosphopantetheinyl transferase Sfp",
        "specific": False,
    },
}


def load(gene: str) -> list[dict]:
    text = (RAW / f"uniprot_{gene}.tsv").read_text(encoding="utf-8")
    return list(csv.DictReader(io.StringIO(text), delimiter="\t"))


def organism_binomial(raw: str) -> str:
    return (raw or "").split(" (")[0].strip()


def main() -> int:
    out_rows: list[dict] = []
    report: list[tuple[str, int, int, int, int]] = []

    for gene, config in GENE_CONFIG.items():
        rows = load(gene)

        # R1 - protein name
        accepted = [r for r in rows if config["pattern"].search(r.get("Protein names") or "")]
        if not accepted:
            print(f"{gene}: no records passed R1, skipping")
            continue

        # R1b - genus must be Bacillus (see the module docstring for why)
        in_genus = [
            r for r in accepted
            if organism_binomial(r.get("Organism", "")).split()[:1] == ["Bacillus"]
        ]
        outside = len(accepted) - len(in_genus)
        reviewed_all = [r for r in accepted if r.get("Reviewed") == "reviewed"]
        reviewed_outside = [
            r["Entry"] for r in reviewed_all
            if organism_binomial(r.get("Organism", "")).split()[:1] != ["Bacillus"]
        ]
        if reviewed_outside:
            print(
                f"       WARNING: reviewed entries outside Bacillus for {gene}: "
                f"{', '.join(reviewed_outside)} - re-examine R1b"
            )
        accepted = in_genus

        # R2 - full length, anchored on the curated reference, NOT on the median.
        # Most UniProt records for srfAA/srfAB are single NRPS modules expressed
        # on their own (~1400 aa), so a median-based filter would keep fragments
        # and throw away the real 3587 aa subunit. The reviewed entry is the
        # biologically correct full length.
        reviewed = [r for r in accepted if r.get("Reviewed") == "reviewed"]
        if reviewed:
            anchor = statistics.median(int(r["Length"]) for r in reviewed)
            anchor_source = f"reviewed ({len(reviewed)} entr{'y' if len(reviewed) == 1 else 'ies'})"
        else:
            anchor = max(int(r["Length"]) for r in accepted)
            anchor_source = "longest record (no reviewed entry available)"
        low, high = anchor * (1 - LENGTH_TOLERANCE), anchor * (1 + LENGTH_TOLERANCE)
        full_length = [
            r for r in accepted
            if r.get("Length", "").isdigit() and low <= int(r["Length"]) <= high
        ]

        # R3 - sequence quality
        clean = []
        for row in full_length:
            sequence = (row.get("Sequence") or "").strip()
            if not sequence:
                continue
            if sequence.upper().count("X") / len(sequence) <= MAX_UNKNOWN_FRACTION:
                clean.append(row)

        # R4 - dedupe identical sequences
        seen: dict[str, str] = {}
        deduped = []
        duplicates = 0
        for row in clean:
            sequence = (row.get("Sequence") or "").strip().upper()
            if sequence in seen:
                duplicates += 1
                continue
            seen[sequence] = row["Entry"]
            deduped.append(row)

        # Prefer reviewed records first, then longest, so the anchor is stable.
        deduped.sort(
            key=lambda r: (
                r.get("Reviewed") != "reviewed",
                -int(r.get("Length") or 0),
                r.get("Entry", ""),
            )
        )

        report.append((gene, len(rows), len(accepted), len(clean), len(deduped)))

        fasta_lines = []
        for row in deduped:
            organism = organism_binomial(row.get("Organism", ""))
            note = (
                f"anchor {anchor:.0f} aa from {anchor_source}; "
                f"accepted {low:.0f}-{high:.0f} aa"
            )
            out_rows.append(
                {
                    "gene_symbol": gene,
                    "gene_family": config["family"],
                    "metabolite_class": "biosurfactant",
                    "product": config["product"],
                    "source_organism": organism,
                    "seq_accession": row["Entry"],
                    "uniprot_url": f"https://www.uniprot.org/uniprotkb/{row['Entry']}/entry",
                    "seq_length_aa": row.get("Length", ""),
                    "uniprot_protein_name": row.get("Protein names", ""),
                    "uniprot_gene_names": row.get("Gene Names", ""),
                    "uniprot_reviewed": row.get("Reviewed", ""),
                    "cluster_specific": "yes" if config["specific"] else "no",
                    "selection_note": note,
                }
            )
            header = f"{row['Entry']}|{gene}|{organism.replace(' ', '_')}"
            sequence = (row.get("Sequence") or "").strip()
            fasta_lines.append(f">{header}\n")
            for start in range(0, len(sequence), 60):
                fasta_lines.append(sequence[start : start + 60] + "\n")

        SEQ_DIR.mkdir(parents=True, exist_ok=True)
        (SEQ_DIR / f"{gene}.faa").write_text("".join(fasta_lines), encoding="utf-8")

        print(
            f"{gene:<6} raw={len(rows):>4}  R1={len(accepted) + outside:>4}  "
            f"R1b={len(accepted):>4} (non-Bacillus dropped: {outside})  "
            f"R2={len(full_length):>4}  R3={len(clean):>4}  R4={len(deduped):>4}  "
            f"(anchor {anchor:.0f} aa from {anchor_source}, kept {low:.0f}-{high:.0f})"
        )

        # The reviewed reference must survive curation, otherwise the anchor
        # logic is broken and the whole set is suspect.
        survived = {r["Entry"] for r in deduped}
        dropped = [r["Entry"] for r in reviewed if r["Entry"] not in survived]
        if dropped:
            print(f"       WARNING: reviewed reference(s) dropped: {', '.join(dropped)}")

    columns = list(out_rows[0].keys())
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    with OUT_PATH.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        writer.writerows(out_rows)

    print(f"\nwrote {len(out_rows)} reference(s) -> {OUT_PATH.relative_to(ROOT)}")
    for gene in GENE_CONFIG:
        count = sum(1 for r in out_rows if r["gene_symbol"] == gene)
        print(f"  {gene:<6} {count}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
