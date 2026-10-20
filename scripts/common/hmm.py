"""Shared MSA / HMM / search helpers.

Keeps HMMER plumbing in one place so every gene family is built the same way.
All easel (pyhmmer) file operations are routed through `ascii_stage` because
HMMER's C file API cannot open non-ASCII paths on Windows.
"""
from __future__ import annotations

import pathlib
import sys

import pyhmmer
import pyhmmer.easel as easel
import pyhmmer.plan7 as plan7
from pyfamsa import Aligner, Sequence

ROOT = pathlib.Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.common import ascii_stage as _ascii  # noqa: E402

ALPHABET = easel.Alphabet.amino()

# Permissive thresholds: report essentially everything so the full score
# distribution (including weak background hits) is visible for calibration.
PERMISSIVE = dict(E=1000.0, domE=1000.0, incE=1000.0, incdomE=1000.0)


def write_fasta(path: pathlib.Path, records: list[tuple[str, str, str]]) -> None:
    """records = [(accession, organism, sequence), ...]"""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        for acc, org, seq in records:
            fh.write(f">{acc}|{org.replace(' ', '_')[:40]}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i : i + 60] + "\n")


def build_msa(records: list[tuple[str, str, str]], path: pathlib.Path) -> None:
    """Align protein sequences with FAMSA (upgma guide tree)."""
    seqs = [Sequence(acc.encode(), seq.encode()) for acc, _org, seq in records]
    aligner = Aligner(guide_tree="upgma")
    msa = aligner.align(seqs)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("wb") as fh:
        for s in msa:
            fh.write(b">" + s.id + b"\n")
            fh.write(s.sequence + b"\n")


def build_hmm(msa_path: pathlib.Path, hmm_path: pathlib.Path, name: str) -> tuple[int, int]:
    """Build an HMM profile from an MSA. Returns (nseq, model length)."""
    staged_msa = _ascii.to_stage(msa_path)
    staged_hmm = _ascii.stage(hmm_path.name)
    with easel.MSAFile(str(staged_msa), digital=True, alphabet=ALPHABET) as mf:
        msa = mf.read()
    msa.name = name.encode()
    builder = plan7.Builder(ALPHABET)
    background = plan7.Background(ALPHABET)
    hmm, _, _ = builder.build_msa(msa, background)
    with open(staged_hmm, "wb") as fh:
        hmm.write(fh)
    _ascii.from_stage(staged_hmm, hmm_path)
    return hmm.nseq, hmm.M


def load_hmm(path: pathlib.Path) -> plan7.HMM:
    with plan7.HMMFile(str(_ascii.to_stage(path))) as hf:
        return hf.read()


def read_seqs(path: pathlib.Path) -> easel.DigitalSequenceBlock:
    with easel.SequenceFile(str(_ascii.to_stage(path)), digital=True, alphabet=ALPHABET) as sf:
        return sf.read_block()


def parse_faa(path: pathlib.Path) -> list[tuple[str, str]]:
    """Minimal FASTA reader -> [(id, sequence), ...]"""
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


def search(hmm: plan7.HMM, seqs: easel.DigitalSequenceBlock) -> list[tuple[str, float, float]]:
    """Return [(target name, bit score, E-value), ...] sorted by score desc."""
    out: list[tuple[str, float, float]] = []
    for hitset in pyhmmer.hmmsearch(hmm, seqs, **PERMISSIVE):
        for hit in hitset:
            out.append((str(hit.name), float(hit.score), float(hit.evalue)))
    return sorted(out, key=lambda t: -t[1])


def search_one(hmm: plan7.HMM, name: str, seq: str, scratch: str) -> float:
    """Score a single sequence against an HMM; return the best bit score."""
    path = _ascii.stage(f"{scratch}.faa")
    path.write_text(f">{name}\n{seq}\n", encoding="utf-8")
    hits = search(hmm, read_seqs(path))
    return hits[0][1] if hits else 0.0
