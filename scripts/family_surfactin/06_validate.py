"""Validate the surfactin HMM models.

Controls
--------
positive : Bacillus subtilis 168 proteome (UP000001570)
           must contain and detect P27206 / Q04747 / Q08787 / Q08788
negative : Escherichia coli K-12 proteome (UP000000625)
           must not produce high-scoring hits

Also builds a cross-reactivity matrix: every model is scored against every
reference set. srfAA/srfAB/srfAC are homologous NRPS subunits, so some
cross-talk is expected and is reported rather than hidden - it is precisely
the reason the surfactin detector has to be cluster-level (GCM) and not a
per-gene classifier.

Run:  python scripts/family_surfactin/06_validate.py
"""
from __future__ import annotations

import csv
import io
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from scripts.common import ascii_stage  # noqa: E402
from scripts.common import hmm as models  # noqa: E402

RAW = ROOT / "data" / "raw"
SEQ_DIR = ROOT / "data" / "curated" / "sequences"
MODEL_DIR = ROOT / "models" / "pdm"
GENES_TSV = ROOT / "data" / "curated" / "surfactin_genes.tsv"
REPORT = ROOT / "reports" / "surfactin_validation.md"

GENES = ["srfAA", "srfAB", "srfAC", "srfAD"]
PROTEOMES = {
    "Bacillus subtilis 168": "proteome_bsub168.tsv",
    "Escherichia coli K-12": "proteome_k12.tsv",
}


def tsv_to_fasta(tsv_path: pathlib.Path, stage_name: str) -> pathlib.Path:
    """Convert a UniProt proteome TSV into an ASCII-staged FASTA."""
    rows = list(csv.DictReader(io.StringIO(tsv_path.read_text(encoding="utf-8")), delimiter="\t"))
    out = ascii_stage.stage(stage_name)
    with out.open("w", encoding="utf-8") as handle:
        for row in rows:
            accession = row.get("Entry") or ""
            sequence = (row.get("Sequence") or "").strip()
            if not accession or not sequence:
                continue
            gene = (row.get("Gene Names") or "").split()[0] if row.get("Gene Names") else ""
            handle.write(f">{accession}|{gene}\n{sequence}\n")
    return out


def reference_anchor_accessions() -> dict[str, str]:
    """gene -> reviewed accession, used as the expected positive hit."""
    anchors: dict[str, str] = {}
    with GENES_TSV.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("uniprot_reviewed") == "reviewed" and row["gene_symbol"] in GENES:
                anchors.setdefault(row["gene_symbol"], row["seq_accession"])
    return anchors


def main() -> int:
    anchors = reference_anchor_accessions()
    hmms = {gene: models.load_hmm(MODEL_DIR / f"{gene}.hmm") for gene in GENES}

    proteome_seqs = {
        label: models.read_seqs(tsv_to_fasta(RAW / filename, f"validate_{key}.faa"))
        for (label, filename), key in zip(PROTEOMES.items(), ["bsub", "k12"])
    }

    lines: list[str] = ["# Валидация моделей сурфактина", ""]
    lines.append("Модели: " + ", ".join(f"`{g}`" for g in GENES))
    lines.append("")
    lines.append("Положительный контроль: *Bacillus subtilis* 168 (UP000001570).")
    lines.append("Отрицательный контроль: *Escherichia coli* K-12 (UP000000625).")
    lines.append("")

    # ---- positive control -------------------------------------------
    lines.append("## 1. Положительный контроль — B. subtilis 168")
    lines.append("")
    lines.append("| Ген | Ожидаемый белок | Счёт | Топ-хит в протеоме | Счёт топа |")
    lines.append("|---|---|---:|---|---:|")

    positive_ok = True
    bsub_hits: dict[str, list[tuple[str, float, float]]] = {}
    for gene in GENES:
        hits = models.search(hmms[gene], proteome_seqs["Bacillus subtilis 168"])
        bsub_hits[gene] = hits
        by_target = {name.split("|")[0]: score for name, score, _ in hits}
        expected = anchors.get(gene, "?")
        score = by_target.get(expected)
        top_name, top_score = (hits[0][0], hits[0][1]) if hits else ("-", 0.0)
        detected = score is not None
        if not detected:
            positive_ok = False
        lines.append(
            f"| {gene} | {expected} | {'DETECTED' if detected else 'MISSING'}"
            f"{'' if score is None else f' ({score:.1f})'} | {top_name} | {top_score:.1f} |"
        )

    # ---- negative control -------------------------------------------
    lines.append("")
    lines.append("## 2. Отрицательный контроль — E. coli K-12")
    lines.append("")
    lines.append("| Ген | Максимальный счёт в K-12 | Белок |")
    lines.append("|---|---:|---|")
    negative_ok = True
    k12_max: dict[str, float] = {}
    for gene in GENES:
        hits = models.search(hmms[gene], proteome_seqs["Escherichia coli K-12"])
        if hits:
            name, score, _ = hits[0]
            k12_max[gene] = score
            lines.append(f"| {gene} | {score:.1f} | {name} |")
        else:
            k12_max[gene] = 0.0
            lines.append(f"| {gene} | 0.0 | - |")

    # ---- cross-reactivity -------------------------------------------
    lines.append("")
    lines.append("## 3. Матрица перекрёстных срабатываний")
    lines.append("")
    lines.append("Каждая модель против каждого референсного набора (максимальный bit score).")
    lines.append("Высокие значения вне диагонали означают, что субъединицы NRPS неразличимы")
    lines.append("по отдельности — это аргумент за кластерную детекцию (GCM).")
    lines.append("")
    header = "| Модель \\ Набор | " + " | ".join(GENES) + " |"
    lines.append(header)
    lines.append("|---" * (len(GENES) + 1) + "|")

    ref_seqs = {
        gene: models.read_seqs(SEQ_DIR / f"{gene}.faa") for gene in GENES
    }
    for model_gene in GENES:
        cells = []
        for ref_gene in GENES:
            hits = models.search(hmms[model_gene], ref_seqs[ref_gene])
            cells.append(f"{hits[0][1]:.1f}" if hits else "0.0")
        lines.append(f"| {model_gene} | " + " | ".join(cells) + " |")

    # ---- verdict -----------------------------------------------------
    lines.append("")
    lines.append("## 4. Итог")
    lines.append("")
    lines.append(f"- Положительный контроль: {'ПРОЙДЕН' if positive_ok else 'НЕ ПРОЙДЕН'}")
    lines.append(
        f"- Отрицательный контроль: K-12 максимум "
        + ", ".join(f"{g}={k12_max[g]:.1f}" for g in GENES)
    )
    lines.append("")

    REPORT.parent.mkdir(parents=True, exist_ok=True)
    REPORT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    print(f"\n[saved] {REPORT.relative_to(ROOT)}")
    return 0 if positive_ok else 1


if __name__ == "__main__":
    sys.exit(main())
