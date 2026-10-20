"""Build curated reference sets for RhlA / RhlB / RhlC and HMM detection models.

Pipeline (miniature version of the full MEOR-GeneDB curation workflow):
    gene-name hits -> name triage -> curated seed set -> dedup
    -> MSA (FAMSA) -> HMM profile (PDM model)

Run:  python scripts/pilot_rhamnolipid/05_build_models.py
"""
from __future__ import annotations

import csv
import io
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from scripts.common import ascii_stage as _ascii  # noqa: E402
from scripts.common import hmm as _models  # noqa: E402
RAW = ROOT / "data" / "raw"
SEQDIR = ROOT / "data" / "curated" / "sequences"
MODELS = ROOT / "models" / "pdm"

# Protein-name patterns identifying the real rhamnolipid enzymes.
PATTERNS: dict[str, list[str]] = {
    "rhlA": [
        r"3-\(3-hydroxydecanoyloxy\)decanoate synthase",
        r"rhamnosyltransferase\s*(1|i)?\s*,?\s*(subunit|chain)\s*a",
        r"rhamnosyltransferase\s*,?\s*subunit\s*a",
    ],
    "rhlB": [
        r"rhamnosyltransferase\s*(1|i)?\s*,?\s*(subunit|chain)\s*b",
        r"rhamnosyltransferase\s*,?\s*subunit\s*b",
    ],
    "rhlC": [
        r"rhamnosyltransferase\s*(-|\s)?\s*2\b",
        r"rhamnosyltransferase\s*(ii)\b",
        r"rhamnosyltransferase\s*,?\s*(subunit|chain)\s*c",
    ],
}

# Dropped even if a pattern above matches (gene-symbol collisions & neighbours).
EXCLUDE = re.compile(
    r"helicase|recq|srmb|cshb|glycosyl transferase family|"
    r"lipopolysaccharide|glucosyltransferase|alpha-amylase|amylosucrase|"
    r"dolichyl|4-alpha-glucanotransferase",
    re.I,
)


def load_rows(path: pathlib.Path) -> list[dict]:
    return list(csv.DictReader(io.StringIO(path.read_text(encoding="utf-8")), delimiter="\t"))


def matches(name: str, gene: str) -> bool:
    if not name or EXCLUDE.search(name):
        return False
    return any(re.search(p, name, re.I) for p in PATTERNS[gene])


def curate(gene: str) -> list[tuple[str, str, str]]:
    picked: dict[str, tuple[str, str, str]] = {}
    for r in load_rows(RAW / f"uniprot_{gene}.tsv"):
        seq = (r.get("Sequence") or "").strip()
        if not seq or not matches(r.get("Protein names", ""), gene):
            continue
        org = (r.get("Organism") or "?").split(" (")[0]
        picked.setdefault(seq, (r.get("Entry", ""), org, seq))
    return list(picked.values())


# A curated sequence that scores below this against a model built without it is
# a broken/foreign member (mis-annotation, wrong family). Absolute floor for now;
# tighten once reference sets are larger.
LOO_FLOOR = 50.0


def loo_scores(records: list[tuple[str, str, str]], gene: str) -> dict[str, float]:
    """Leave-one-out bit score for every curated sequence."""
    triples = [(a, o, s) for a, o, s in records]
    scores: dict[str, float] = {}
    for i, (acc, org, seq) in enumerate(records):
        train = triples[:i] + triples[i + 1 :]
        if len(train) < 2:
            continue
        msa = _ascii.stage(f"loo_{gene}_{i}.msa")
        hmm_p = _ascii.stage(f"loo_{gene}_{i}.hmm")
        _models.build_msa(train, msa)
        _models.build_hmm(msa, hmm_p, name=f"LOO_{gene}")
        scores[acc] = _models.search_one(_models.load_hmm(hmm_p), acc, seq, f"hold_{gene}_{i}")
        hmm_p.unlink(missing_ok=True)
    return scores


def prune_outliers(gene: str, records: list[tuple[str, str, str]]) -> tuple[list[tuple[str, str, str]], list[tuple[str, float]]]:
    """Iteratively drop curated sequences that fail the leave-one-out floor."""
    dropped: list[tuple[str, float]] = []
    current = records
    for _ in range(3):
        scores = loo_scores(current, gene)
        bad = [(a, s) for a, s in scores.items() if s < LOO_FLOOR]
        if not bad:
            break
        badset = {a for a, _ in bad}
        dropped.extend(bad)
        current = [r for r in current if r[0] not in badset]
    return current, dropped


def main() -> int:
    summary: list[tuple[str, int, int, int, int]] = []

    for gene in ["rhlA", "rhlB", "rhlC"]:
        raw_records = curate(gene)
        records, dropped = prune_outliers(gene, raw_records)
        if not records:
            print(f"!! {gene}: reference set empty after pruning", file=sys.stderr)
            return 1

        faa = SEQDIR / f"{gene}.faa"
        msa = SEQDIR / f"{gene}.msa.fasta"
        hmm = MODELS / f"{gene}.hmm"

        _models.write_fasta(faa, records)
        _models.build_msa(records, msa)
        nseq, mlen = _models.build_hmm(msa, hmm, name=f"MEOR_{gene}")
        summary.append((gene, len(records), len(dropped), nseq, mlen))

        print(f"\n=== {gene} ===")
        print(f"    curated after triage : {len(raw_records)}")
        print(f"    pruned as outliers   : {len(dropped)}")
        for acc, score in dropped:
            print(f"        - dropped {acc} (LOO {score:.1f} bits)")
        print(f"    final reference set  : {len(records)} sequences")
        print(f"    HMM                  : {nseq} seqs, {mlen} match states")

    print("\n" + "=" * 70)
    print(f"{'gene':<6}{'curated':>9}{'dropped':>9}{'final':>7}{'model len':>11}")
    for gene, n, d, nseq, mlen in summary:
        print(f"{gene:<6}{n:>9}{d:>9}{nseq:>7}{mlen:>11}")
    print(f"\ntotal curated protein sequences: {sum(s[1] for s in summary)} "
          f"(dropped {sum(s[2] for s in summary)})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
