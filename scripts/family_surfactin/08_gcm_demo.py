"""Gene-cluster (GCM) demonstration for surfactin, with a specificity check.

What this script establishes
----------------------------
1. Cluster-level detection works: B. subtilis 168 and an independent
   B. siamensis genome are both called by the models, and for B. subtilis the
   call agrees with UniProt's own surfactin annotations.
2. Cluster-level detection alone is NOT sufficient for specificity. With
   permissive thresholds Bacillus cereus ATCC 14579 is also called, because
   it carries its own NRPS cluster BC_2451-BC_2458 (six "Peptide synthetase"
   genes plus a PPTase and a thioesterase). UniProt annotates no surfactin
   gene there. This is a genuine false positive of the method, reported as
   such rather than tuned away silently.

Two cutoff sets are therefore evaluated side by side:
  permissive : midpoint between the weakest held-out true homologue (LOO) and
               the best E. coli hit.
  strict     : 90 % of the weakest held-out true homologue.

The strict margin was chosen AFTER seeing the B. cereus false positive.
It is therefore a fitted parameter, not an independent validation, and the
report says so. It removes the false positive on this panel, which is
encouraging but not proof: that needs a benchmark on many genomes.

Rule (identical for both cutoff sets)
    cluster called  <=>  >= 3 of 4 subunits matched to DISTINCT proteins,
                         each above its cutoff.
The distinct-protein clause was added after the first version counted one
3424-aa peptide synthetase (Q81DB4) as three different subunits.

Limitation: genomic adjacency is not verified (needs GFF/GBK coordinates).
Locus tags are printed so a human can see the arrangement.

Run:  python scripts/family_surfactin/08_gcm_demo.py
"""
from __future__ import annotations

import csv
import io
import itertools
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from scripts.common import ascii_stage  # noqa: E402
from scripts.common import hmm as models  # noqa: E402

RAW = ROOT / "data" / "raw"
MODEL_DIR = ROOT / "models" / "pdm"
CUTOFFS = ROOT / "data" / "curated" / "surfactin_cutoffs.tsv"
REPORT = ROOT / "reports" / "surfactin_gcm_demo.md"
OUT_TSV = ROOT / "data" / "curated" / "surfactin_gcm_demo.tsv"

GENES = ["srfAA", "srfAB", "srfAC", "srfAD"]
TOP_CANDIDATES = 5
STRICT_MARGIN = 0.90

PANEL = [
    ("bsub168", "Bacillus subtilis 168", "продуцент (эталон оперона)"),
    ("bsiamensis", "Bacillus siamensis", "независимый геном"),
    ("bcer", "Bacillus cereus ATCC 14579", "не продуцент (свой NRPS-кластер)"),
    ("k12", "Escherichia coli K-12", "не продуцент"),
]


def load_cutoffs() -> tuple[dict[str, float], dict[str, float]]:
    with CUTOFFS.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    permissive = {r["gene_symbol"]: float(r["cutoff_vs_background_bits"]) for r in rows}
    strict = {r["gene_symbol"]: float(r["loo_min_bits"]) * STRICT_MARGIN for r in rows}
    return permissive, strict


def proteome_fasta(key: str) -> tuple[pathlib.Path, list[dict]]:
    tsv = RAW / f"proteome_{key}.tsv"
    rows = list(csv.DictReader(io.StringIO(tsv.read_text(encoding="utf-8")), delimiter="\t"))
    out = ascii_stage.stage(f"gcm_{key}.faa")
    with out.open("w", encoding="utf-8") as handle:
        for row in rows:
            sequence = (row.get("Sequence") or "").strip()
            if not sequence:
                continue
            gene = (row.get("Gene Names") or "").split()[:1]
            handle.write(f">{row['Entry']}|{gene[0] if gene else ''}\n{sequence}\n")
    return out, rows


def uniprot_annotated_surfactin(rows: list[dict]) -> list[str]:
    hits = []
    for row in rows:
        if "surfactin" in (row.get("Protein names") or "").lower():
            gene = (row.get("Gene Names") or "").split()[:1]
            hits.append(f"{row['Entry']}|{gene[0] if gene else '?'}|{row.get('Length')}aa")
    return hits


def assign_distinct(
    candidates: dict[str, list[tuple[str, float]]]
) -> tuple[dict[str, tuple[str, float] | None], int]:
    """Injectively match subunits to proteins, maximising matched subunits."""
    options = {gene: [None] + candidates.get(gene, [])[:TOP_CANDIDATES] for gene in GENES}

    best: tuple[int, float, dict[str, tuple[str, float] | None]] | None = None
    for combo in itertools.product(*(options[g] for g in GENES)):
        assigned = [c for c in combo if c is not None]
        names = [c[0] for c in assigned]
        if len(names) != len(set(names)):
            continue
        count = len(assigned)
        total = sum(c[1] for c in assigned)
        if best is None or (count, total) > (best[0], best[1]):
            best = (count, total, dict(zip(GENES, combo)))

    if best is None:
        return {gene: None for gene in GENES}, 0
    return best[2], best[0]


def evaluate(
    hits: dict[str, list[tuple[str, float, float]]], cutoffs: dict[str, float]
) -> tuple[dict[str, tuple[str, float] | None], int, bool]:
    candidates = {
        gene: [(name, score) for name, score, _ in hits[gene] if score >= cutoffs[gene]]
        for gene in GENES
    }
    assignment, n_distinct = assign_distinct(candidates)
    return assignment, n_distinct, n_distinct >= 3


def fmt_assignment(assignment: dict[str, tuple[str, float] | None], raw_best: dict[str, float]) -> str:
    cells = []
    for gene in GENES:
        assigned = assignment[gene]
        cells.append(f"✓ {assigned[1]:.0f}" if assigned else f"— ({raw_best[gene]:.0f})")
    return " | ".join(cells)


def main() -> int:
    permissive_cutoffs, strict_cutoffs = load_cutoffs()
    hmms = {gene: models.load_hmm(MODEL_DIR / f"{gene}.hmm") for gene in GENES}

    lines = ["# GCM-демонстрация: детекция кластера сурфактина", ""]
    lines.append("Правило: кластер найден, если **≥3 из 4** субъединиц сопоставлены")
    lines.append("**разным белкам** и каждая превышает свой порог.")
    lines.append("")
    lines.append("Требование «разные белки» появилось после реальной ошибки: первая версия")
    lines.append("правила сочла *B. cereus* продуцентом, потому что один белок Q81DB4")
    lines.append("(3424 а.к.) превысил порог сразу для srfAA, srfAB и srfAC.")
    lines.append("")
    lines.append("**Ограничение:** геномная смежность не проверяется — нужны координаты")
    lines.append("генов (GFF/GBK). Локус-теги приведены для ручной проверки.")
    lines.append("")

    hits_by_proteome: dict[str, dict[str, list[tuple[str, float, float]]]] = {}
    rows_by_proteome: dict[str, list[dict]] = {}

    for key, _label, _role in PANEL:
        fasta, rows = proteome_fasta(key)
        seqs = models.read_seqs(fasta)
        hits_by_proteome[key] = {gene: models.search(hmms[gene], seqs) for gene in GENES}
        rows_by_proteome[key] = rows

    # ---------- table 1: permissive ----------
    lines.append("## 1. Мягкий порог (середина между LOO-минимумом и фоном K-12)")
    lines.append("")
    lines.append("Пороги: " + ", ".join(f"`{g}`={permissive_cutoffs[g]:.0f}" for g in GENES))
    lines.append("")
    lines.append("| Организм | Роль | " + " | ".join(GENES) + " | Разных белков | Кластер |")
    lines.append("|---|---|" + "---:|" * len(GENES) + "---:|---|")

    permissive_result: dict[str, tuple[int, bool]] = {}
    for key, label, role in PANEL:
        hits = hits_by_proteome[key]
        raw_best = {g: (hits[g][0][1] if hits[g] else 0.0) for g in GENES}
        assignment, n_distinct, cluster = evaluate(hits, permissive_cutoffs)
        permissive_result[key] = (n_distinct, cluster)
        lines.append(
            f"| {label} | {role} | " + fmt_assignment(assignment, raw_best)
            + f" | {n_distinct}/4 | {'ДА' if cluster else 'нет'} |"
        )

    # ---------- table 2: strict ----------
    lines.append("")
    lines.append("## 2. Строгий порог (90 % от LOO-минимума)")
    lines.append("")
    lines.append("Пороги: " + ", ".join(f"`{g}`={strict_cutoffs[g]:.0f}" for g in GENES))
    lines.append("")
    lines.append("| Организм | Роль | " + " | ".join(GENES) + " | Разных белков | Кластер |")
    lines.append("|---|---|" + "---:|" * len(GENES) + "---:|---|")

    strict_result: dict[str, tuple[int, bool]] = {}
    for key, label, role in PANEL:
        hits = hits_by_proteome[key]
        raw_best = {g: (hits[g][0][1] if hits[g] else 0.0) for g in GENES}
        assignment, n_distinct, cluster = evaluate(hits, strict_cutoffs)
        strict_result[key] = (n_distinct, cluster)
        lines.append(
            f"| {label} | {role} | " + fmt_assignment(assignment, raw_best)
            + f" | {n_distinct}/4 | {'ДА' if cluster else 'нет'} |"
        )

    # ---------- details ----------
    for key, label, _role in PANEL:
        rows = rows_by_proteome[key]
        annotated = uniprot_annotated_surfactin(rows)
        lines.append("")
        lines.append(f"### {label}")
        lines.append("")
        lines.append(f"- Аннотации UniProt «surfactin»: {len(annotated)}")
        for item in annotated[:8]:
            lines.append(f"  - `{item}`")
        lines.append("- Сопоставление при строгом пороге:")
        hits = hits_by_proteome[key]
        raw_best = {g: (hits[g][0][1] if hits[g] else 0.0) for g in GENES}
        assignment, _n, _c = evaluate(hits, strict_cutoffs)
        for gene in GENES:
            assigned = assignment[gene]
            if assigned is None:
                lines.append(
                    f"  - `{gene}`: не сопоставлено (лучший хит "
                    f"{raw_best[gene]:.1f} бит, порог {strict_cutoffs[gene]:.0f})"
                )
            else:
                lines.append(f"  - `{gene}`: {assigned[1]:.1f} бит → `{assigned[0]}`")

    # ---------- conclusion ----------
    lines.append("")
    lines.append("## 3. Вывод")
    lines.append("")
    lines.append(
        "Мягкий порог даёт ложноположительный вызов у *B. cereus* "
        f"({permissive_result['bcer'][0]}/4). Это не сбой кода, а свойство метода: "
        "у *B. cereus* ATCC 14579 есть собственный NRPS-кластер BC_2451–BC_2458 "
        "(шесть «Peptide synthetase», PPTаза BC_2457, тиоэстераза BC_2458), "
        "и целобелковые HMM-модели узнают в нём сурфактиновые субъединицы."
    )
    lines.append("")
    lines.append(
        f"Строгий порог убирает этот ложный вызов "
        f"({strict_result['bcer'][0]}/4) и сохраняет оба продуцента "
        f"({strict_result['bsub168'][0]}/4 и {strict_result['bsiamensis'][0]}/4). "
        "Но порог 90 % подобран **после** просмотра контроля, поэтому это "
        "подгонка, а не независимая проверка."
    )
    lines.append("")
    lines.append("Что из этого следует для проекта:")
    lines.append("")
    lines.append("1. Детекция кластера работает и переносится на независимый геном.")
    lines.append("2. Целобелковые HMM не обеспечивают специфичность к сурфактину: нужен")
    lines.append("   доменный уровень (A-домены, код специфичности субстрата) и проверка")
    lines.append("   смежности генов. Это следующий шаг, а не подкрутка порога.")
    lines.append("3. Пороги, подобранные на одном контрольном наборе, нельзя публиковать")
    lines.append("   как окончательные; нужен бенчмарк на многих геномах.")
    lines.append("")

    REPORT.parent.mkdir(parents=True, exist_ok=True)
    REPORT.write_text("\n".join(lines) + "\n", encoding="utf-8")

    # machine-readable summary
    out_rows = []
    for key, label, role in PANEL:
        annotated = len(uniprot_annotated_surfactin(rows_by_proteome[key]))
        out_rows.append(
            {
                "proteome": key,
                "organism": label,
                "role": role,
                "uniprot_surfactin_annotations": annotated,
                "permissive_distinct": permissive_result[key][0],
                "permissive_cluster": "yes" if permissive_result[key][1] else "no",
                "strict_distinct": strict_result[key][0],
                "strict_cluster": "yes" if strict_result[key][1] else "no",
            }
        )

    with OUT_TSV.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(out_rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(out_rows)

    print("\n".join(lines))
    print(f"\n[saved] {REPORT.relative_to(ROOT)}")
    print(f"[saved] {OUT_TSV.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
