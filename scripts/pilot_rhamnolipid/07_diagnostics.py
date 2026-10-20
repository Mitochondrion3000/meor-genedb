"""Diagnostics for the rhamnolipid pilot + master table generation.

Investigates:
  - what the background hits actually are (P75736, P77044, P17443, ...)
  - which curated sequence is the weak outlier in leave-one-out for rhlA

Also emits data/curated/rhamnolipid_genes.tsv - the rhamnolipid family table (assembled into the master by scripts/curated/build_master.py).

Run:  python scripts/pilot_rhamnolipid/07_diagnostics.py
"""
from __future__ import annotations

import csv
import datetime as dt
import io
import pathlib
import sys

import requests

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from scripts.common import ascii_stage as _ascii  # noqa: E402
from scripts.common import hmm as _models  # noqa: E402
RAW = ROOT / "data" / "raw"
SEQDIR = ROOT / "data" / "curated" / "sequences"
MODELS = ROOT / "models" / "pdm"
CURATED = ROOT / "data" / "curated"
REPORTS = ROOT / "reports"
REPORTS.mkdir(parents=True, exist_ok=True)

GENES = ["rhlA", "rhlB", "rhlC"]

META = {
    "rhlA": dict(
        family="rhamnosyltransferase_1_subunit_A",
        product="3-(3-hydroxydecanoyloxy)decanoate synthase (HAA synthase)",
        mechanism="IFT_reduction",
    ),
    "rhlB": dict(
        family="rhamnosyltransferase_1_subunit_B",
        product="Rhamnosyltransferase 1 (mono-rhamnolipid synthase)",
        mechanism="IFT_reduction",
    ),
    "rhlC": dict(
        family="rhamnosyltransferase_2",
        product="Rhamnosyltransferase 2 (di-rhamnolipid synthase)",
        mechanism="IFT_reduction",
    ),
}

# accessions worth explaining in the report
INTERESTING = ["P75736", "P77044", "P77538", "P17443", "G3XCU7", "Q9HW01", "Q51553", "Q9HYD1"]


def describe(accs: list[str]) -> dict[str, str]:
    """Fetch protein name + organism for accessions from UniProt."""
    out: dict[str, str] = {}
    r = requests.get(
        "https://rest.uniprot.org/uniprotkb/stream",
        params={
            "query": " OR ".join(f"accession:{a}" for a in accs),
            "format": "tsv",
            "fields": "accession,protein_name,organism_name,length",
        },
        timeout=120,
    )
    r.raise_for_status()
    for row in csv.DictReader(io.StringIO(r.text), delimiter="\t"):
        out[row["Entry"]] = (
            f"[{row.get('Organism','')[:34]}] {row.get('Protein names','')[:80]} "
            f"(len={row.get('Length','')})"
        )
    return out


def loo_detail(gene: str) -> list[tuple[str, float]]:
    recs = _models.parse_faa(SEQDIR / f"{gene}.faa")
    triples = [(n.split("|")[0], "", s) for n, s in recs]
    out: list[tuple[str, float]] = []
    for i, (name, seq) in enumerate(recs):
        train = triples[:i] + triples[i + 1 :]
        msa = _ascii.stage(f"loo_{gene}_{i}.msa")
        hmm_p = _ascii.stage(f"loo_{gene}_{i}.hmm")
        _models.build_msa(train, msa)
        _models.build_hmm(msa, hmm_p, name=f"LOO_{gene}")
        out.append((name, _models.search_one(_models.load_hmm(hmm_p), name.split("|")[0], seq, f"h_{gene}_{i}")))
        hmm_p.unlink(missing_ok=True)
    return sorted(out, key=lambda t: t[1])


def write_master_table(quality: dict[str, float]) -> pathlib.Path:
    rows = []
    for gi, gene in enumerate(GENES, start=1):
        for j, (name, seq) in enumerate(_models.parse_faa(SEQDIR / f"{gene}.faa"), start=1):
            acc = name.split("|")[0]
            org = name.split("|")[1].replace("_", " ") if "|" in name else ""
            m = META[gene]
            # confidence reflects how cleanly the sequence fits its own family
            conf = "high" if quality.get(gene, 0.0) >= 200 else "medium"
            rows.append({
                "gene_id": f"MEOR:{gi:03d}{j:03d}",
                "gene_symbol": gene,
                "gene_family": m["family"],
                "metabolite_class": "biosurfactant",
                "product": m["product"],
                "meor_mechanism": m["mechanism"],
                "source_organism": org,
                "seq_accession": acc,
                "seq_db": "UniProtKB",
                "seq_length_aa": len(seq),
                "evidence_type": "homology",
                "evidence_strength": 4,
                "ref_pmid": "",
                "model_type": "PDM",
                "curator": "auto+pending_review",
                "curation_date": dt.date.today().isoformat(),
                "confidence": conf,
            })
    path = CURATED / "rhamnolipid_genes.tsv"
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    return path


def main() -> int:
    lines: list[str] = []
    log = lines.append
    log("# Pilot diagnostics - background hits and outliers\n")

    log("## What are the background hits?\n")
    for acc, desc in describe(INTERESTING).items():
        log(f"- `{acc}` {desc}")
    log("")

    log("## Leave-one-out per sequence (bits, ascending)\n")
    quality: dict[str, float] = {}
    for gene in GENES:
        detail = loo_detail(gene)
        quality[gene] = detail[0][1] if detail else 0.0
        log(f"### {gene}  (n={len(detail)})")
        for name, score in detail:
            flag = "  <-- weak outlier" if score < 100 else ""
            log(f"- `{name[:44]}` {score:8.1f}{flag}")
        log("")

    log("## Reference-set quality\n")
    log("| gene | weakest member (LOO bits) | confidence |")
    log("|---|---:|---|")
    for gene in GENES:
        conf = "high" if quality[gene] >= 200 else "medium"
        log(f"| {gene} | {quality[gene]:.1f} | {conf} |")
    log("")

    path = write_master_table(quality)
    n = sum(1 for _ in path.read_text(encoding="utf-8").splitlines()) - 1
    log(f"## Master table\n\n- written: `{path.relative_to(ROOT)}` ({n} rows)")

    out = REPORTS / "pilot_rhamnolipid_diagnostics.md"
    out.write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))
    print(f"\n[saved] {out.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

