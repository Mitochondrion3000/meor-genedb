"""Validate the RhlA/RhlB/RhlC HMM models and calibrate detection cutoffs.

Checks performed:
  1. Cross-reactivity   - each model against the curated seed sets of all genes.
  2. Positive control   - detection in Pseudomonas aeruginosa PAO1 (producer).
  3. Negative control   - background signal in Escherichia coli K-12 (non-producer).
  4. Cutoff calibration - leave-one-out scores of true positives (models are
                          rebuilt without the held-out sequence, so scores are
                          not inflated by self-hits) vs the best background hit.

Run:  python scripts/pilot_rhamnolipid/06_validate.py
"""
from __future__ import annotations

import csv
import io
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from scripts.common import ascii_stage as _ascii  # noqa: E402
from scripts.common import hmm as _models  # noqa: E402
RAW = ROOT / "data" / "raw"
SEQDIR = ROOT / "data" / "curated" / "sequences"
MODELS = ROOT / "models" / "pdm"
REPORTS = ROOT / "reports"
REPORTS.mkdir(parents=True, exist_ok=True)

GENES = ["rhlA", "rhlB", "rhlC"]
CANDIDATE_FLOOR = 25.0  # bits


def tsv_to_fasta(tsv: pathlib.Path, name: str) -> pathlib.Path:
    dst = _ascii.stage(name)
    if dst.exists() and dst.stat().st_mtime >= tsv.stat().st_mtime:
        return dst
    rows = csv.DictReader(io.StringIO(tsv.read_text(encoding="utf-8")), delimiter="\t")
    with dst.open("w", encoding="utf-8") as fh:
        for r in rows:
            seq = (r.get("Sequence") or "").strip()
            org = (r.get("Organism") or "").split(" (")[0].replace(" ", "_")
            if seq:
                fh.write(f">{r['Entry']}|{org}\n{seq}\n")
    return dst


def loo_scores(gene: str) -> list[float]:
    """Leave-one-out bit scores: rebuild the model without each sequence."""
    recs = _models.parse_faa(SEQDIR / f"{gene}.faa")
    triples = [(n.split("|")[0], "", s) for n, s in recs]
    scores: list[float] = []
    for i, (name, seq) in enumerate(recs):
        train = triples[:i] + triples[i + 1 :]
        if len(train) < 2:
            continue
        msa = _ascii.stage(f"loo_{gene}_{i}.msa")
        hmm_p = MODELS / f".loo_{gene}_{i}.hmm"
        _models.build_msa(train, msa)
        _models.build_hmm(msa, hmm_p, name=f"LOO_{gene}")
        score = _models.search_one(_models.load_hmm(hmm_p), name.split("|")[0], seq, f"hold_{gene}_{i}")
        scores.append(score)
        hmm_p.unlink(missing_ok=True)
    return scores


def main() -> int:
    proteomes = {
        "PAO1 (producer)": tsv_to_fasta(RAW / "proteome_pao1.tsv", "pao1.faa"),
        "K-12 (non-producer)": tsv_to_fasta(RAW / "proteome_k12.tsv", "k12.faa"),
    }
    seeds = {g: _models.read_seqs(SEQDIR / f"{g}.faa") for g in GENES}
    hmms = {g: _models.load_hmm(MODELS / f"{g}.hmm") for g in GENES}

    lines: list[str] = []
    log = lines.append
    log("# Pilot validation - rhamnolipid gene detection models\n")
    log(f"Candidate reporting floor: {CANDIDATE_FLOOR:.0f} bits. Search uses permissive\n"
        f"thresholds so weak background hits stay visible.\n")

    # --- 1. cross-reactivity ------------------------------------------------
    log("## 1. Cross-reactivity: models vs curated seed sets\n")
    log("| model \\ target | " + " | ".join(GENES) + " |")
    log("|---|" + "---:|" * len(GENES))
    for m in GENES:
        cells = [f"{len(_models.search(hmms[m], seeds[t]))}" for t in GENES]
        log(f"| **{m}** | " + " | ".join(cells) + " |")
    log("")

    # --- 2/3. controls ------------------------------------------------------
    detection: dict[str, dict[str, list[tuple[str, float, float]]]] = {}
    for label, path in proteomes.items():
        seqs = _models.read_seqs(path)
        log(f"## {label}\n")
        log(f"proteins searched: **{len(seqs)}**\n")
        detection[label] = {}
        for gene in GENES:
            hits = _models.search(hmms[gene], seqs)
            detection[label][gene] = hits
            strong = [h for h in hits if h[1] >= CANDIDATE_FLOOR]
            log(f"### {gene}")
            log(f"- hits reported (any score): **{len(hits)}**")
            log(f"- hits above {CANDIDATE_FLOOR:.0f} bits: **{len(strong)}**")
            for name, score, ev in hits[:3]:
                log(f"  - `{name[:56]}` score={score:.1f} bits, E={ev:.1e}")
            log("")

    # --- 4. cutoff calibration (leave-one-out) ------------------------------
    log("## 4. Cutoff calibration (leave-one-out true positives)\n")
    log("| gene | n | LOO TP min (bits) | LOO TP median | best K-12 hit (bits) | margin | suggested cutoff (bits) |")
    log("|---|---:|---:|---:|---:|---:|---:|")
    cutoffs: dict[str, float] = {}
    for gene in GENES:
        tp = loo_scores(gene)
        k12 = [s for _, s, _ in detection["K-12 (non-producer)"][gene]]
        tp_min = min(tp) if tp else 0.0
        tp_med = sorted(tp)[len(tp) // 2] if tp else 0.0
        best_neg = max(k12) if k12 else 0.0
        cut = (tp_min + best_neg) / 2
        cutoffs[gene] = cut
        log(f"| {gene} | {len(tp)} | {tp_min:.1f} | {tp_med:.1f} | {best_neg:.1f} | "
            f"{tp_min - best_neg:+.1f} | {cut:.1f} |")
    log("")

    log("## 5. Verdict\n")
    for label in proteomes:
        log(f"**{label}**")
        for gene in GENES:
            passing = [n for n, s, _ in detection[label][gene] if s >= cutoffs[gene]]
            mark = "DETECTED" if passing else "-"
            log(f"- {gene}: {mark} ({len(passing)} protein(s) above {cutoffs[gene]:.0f} bits)"
                + (f" -> `{', '.join(p[:34] for p in passing[:3])}`" if passing else ""))
        log("")
    log("Suggested cutoffs (bits): " + ", ".join(f"{g}={v:.1f}" for g, v in cutoffs.items()))

    out = REPORTS / "pilot_rhamnolipid_validation.md"
    out.write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))
    print(f"\n[saved] {out.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
