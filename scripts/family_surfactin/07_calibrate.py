"""Calibrate detection cutoffs for the surfactin models (leave-one-out).

Method (same idea as the rhamnolipid pilot)
-------------------------------------------
For every reference sequence, build an HMM without it and score it with that
model. Those held-out scores are the honest lower bound for a true homologue,
because the sequence was never seen by the model.

Difference from the pilot: the pilot re-ran FAMSA for every held-out model.
Here the existing alignment is reused and the held-out row is removed. Each
gene's reference set is nearly identical in length (srfAA: ten 3587-aa
proteins), so re-aligning would reproduce the same columns; the shortcut
keeps the run in minutes instead of hours.

Then the cutoff is placed half-way between the weakest true positive (LOO
minimum) and the strongest false positive, considering two kinds of false
positive separately:
    - background  : best hit in E. coli K-12
    - paralogue  : best hit on another surfactin subunit (srfAA vs srfAB ...)

If the paralogue score is at or above the LOO minimum, the two subunits
cannot be told apart by a single-gene cutoff, and that is reported instead of
inventing a number.

Run:  python scripts/family_surfactin/07_calibrate.py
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
REPORT = ROOT / "reports" / "surfactin_calibration.md"
CUTOFF_TSV = ROOT / "data" / "curated" / "surfactin_cutoffs.tsv"

GENES = ["srfAA", "srfAB", "srfAC", "srfAD"]


def parse_msa(path: pathlib.Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    name: str | None = None
    chunks: list[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if name is not None:
                records.append((name, "".join(chunks)))
            name, chunks = line[1:].strip(), []
        elif line.strip():
            chunks.append(line.strip())
    if name is not None:
        records.append((name, "".join(chunks)))
    return records


def write_msa(path: pathlib.Path, records: list[tuple[str, str]]) -> None:
    with path.open("w", encoding="utf-8") as handle:
        for name, aligned in records:
            handle.write(f">{name}\n{aligned}\n")


def loo_scores(gene: str) -> dict[str, float]:
    """held-out accession -> bit score from a model that never saw it."""
    aligned = parse_msa(SEQ_DIR / f"{gene}.msa.fasta")
    # The MSA carries bare accessions; the .faa headers are ACC|gene|organism.
    unaligned = {
        name.split("|")[0]: sequence
        for name, sequence in models.parse_faa(SEQ_DIR / f"{gene}.faa")
    }
    scores: dict[str, float] = {}

    for index, (identifier, _aligned) in enumerate(aligned):
        accession = identifier.split("|")[0]
        sequence = unaligned.get(accession)
        if sequence is None:
            print(f"  WARNING: {gene} {accession} present in MSA but not in .faa")
            continue

        subset = aligned[:index] + aligned[index + 1 :]
        if len(subset) < 3:
            continue

        msa_path = ascii_stage.stage(f"loo_{gene}_{index}.msa")
        write_msa(msa_path, subset)
        hmm_path = ascii_stage.stage(f".loo_{gene}_{index}.hmm")
        models.build_hmm(msa_path, hmm_path, name=f"LOO_{gene}")
        scores[accession] = models.search_one(
            models.load_hmm(hmm_path), accession, sequence, f"hold_{gene}_{index}"
        )
        msa_path.unlink(missing_ok=True)
        hmm_path.unlink(missing_ok=True)

    return scores


def proteome_fasta(tsv_path: pathlib.Path, stage_name: str) -> pathlib.Path:
    out = ascii_stage.stage(stage_name)
    rows = csv.DictReader(io.StringIO(tsv_path.read_text(encoding="utf-8")), delimiter="\t")
    with out.open("w", encoding="utf-8") as handle:
        for row in rows:
            sequence = (row.get("Sequence") or "").strip()
            if sequence:
                handle.write(f">{row['Entry']}|{(row.get('Gene Names') or '').split()[:1]}\n{sequence}\n")
    return out


def main() -> int:
    hmms = {gene: models.load_hmm(MODEL_DIR / f"{gene}.hmm") for gene in GENES}
    refs = {gene: models.read_seqs(SEQ_DIR / f"{gene}.faa") for gene in GENES}
    k12 = models.read_seqs(proteome_fasta(RAW / "proteome_k12.tsv", "calib_k12.faa"))

    # strongest false positive of each kind, per model
    background = {gene: max((s for _, s, _ in models.search(hmms[gene], k12)), default=0.0) for gene in GENES}
    paralogue: dict[str, float] = {}
    for model_gene in GENES:
        best = 0.0
        for ref_gene in GENES:
            if ref_gene == model_gene:
                continue
            hits = models.search(hmms[model_gene], refs[ref_gene])
            if hits:
                best = max(best, hits[0][1])
        paralogue[model_gene] = best

    lines = ["# Калибровка порогов детекции сурфактина", ""]
    lines.append("Порог = середина между слабейшим истинным гомологом (leave-one-out)")
    lines.append("и сильнейшим ложным срабатыванием. LOO-модель не видела оцениваемую")
    lines.append("последовательность, поэтому оценка не завышена self-хитом.")
    lines.append("")
    lines.append("| Ген | n | LOO min | LOO медиана | фон K-12 | паралог | порог vs фон | порог vs паралог |")
    lines.append("|---|---:|---:|---:|---:|---:|---:|---:|")

    rows: list[dict] = []
    separable_all = True

    for gene in GENES:
        scores = loo_scores(gene)
        values = sorted(scores.values())
        loo_min = values[0] if values else 0.0
        loo_median = values[len(values) // 2] if values else 0.0
        bg = background[gene]
        par = paralogue[gene]

        cutoff_bg = (loo_min + bg) / 2
        cutoff_par = (loo_min + par) / 2 if par < loo_min else None
        if cutoff_par is None:
            separable_all = False

        lines.append(
            f"| {gene} | {len(values)} | {loo_min:.1f} | {loo_median:.1f} | {bg:.1f} | {par:.1f} | "
            f"{cutoff_bg:.1f} | {'—' if cutoff_par is None else f'{cutoff_par:.1f}'} |"
        )
        rows.append(
            {
                "gene_symbol": gene,
                "n_references": len(values),
                "loo_min_bits": f"{loo_min:.1f}",
                "loo_median_bits": f"{loo_median:.1f}",
                "k12_max_bits": f"{bg:.1f}",
                "paralogue_max_bits": f"{par:.1f}",
                "cutoff_vs_background_bits": f"{cutoff_bg:.1f}",
                "cutoff_vs_paralogue_bits": "" if cutoff_par is None else f"{cutoff_par:.1f}",
                "paralogue_separable": "yes" if cutoff_par is not None else "no",
            }
        )

    lines.append("")
    lines.append("## Вывод")
    lines.append("")
    if separable_all:
        lines.append("Все субъединицы разделимы по одиночному порогу.")
    else:
        lines.append(
            "Не все субъединицы разделимы: у части моделей сильнейший паралог "
            "набирает не меньше, чем слабейший истинный гомолог. Это ожидаемо — "
            "srfAA/srfAB/srfAC являются гомологичными NRPS-субъединицами с одинаковой "
            "доменной архитектурой. Практический вывод: детекция сурфактина должна быть "
            "кластерной (GCM — совместное присутствие srfAA–srfAD в окне генома), "
            "а не покомпонентной."
        )
    lines.append("")

    REPORT.parent.mkdir(parents=True, exist_ok=True)
    REPORT.write_text("\n".join(lines) + "\n", encoding="utf-8")

    with CUTOFF_TSV.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    print("\n".join(lines))
    print(f"\n[saved] {REPORT.relative_to(ROOT)}")
    print(f"[saved] {CUTOFF_TSV.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
