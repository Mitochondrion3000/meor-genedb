"""Tag every source organism in the master table with reservoir conditions.

For each organism the annotator walks a descending cascade of evidence:

    1. BacDive records for the species             -> high confidence
    2. curated genus table (genera_physiology.tsv) -> medium confidence
    3. BacDive records for the genus               -> medium confidence
    4. vocabulary default                          -> low confidence, needs review

Every axis (thermal / salinity / oxygen) is resolved independently and the
winning tier is written next to the value, so a curator can filter the
result by how much it can be trusted.

Run:
    python scripts/conditions/annotate_organisms.py
    python scripts/conditions/annotate_organisms.py --only Pseudomonas
"""
from __future__ import annotations

import argparse
import csv
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

import yaml  # noqa: E402

from scripts.common import bacdive  # noqa: E402
from scripts.common.physiology import Condition, condition_from_records  # noqa: E402

CONFIG_PATH = ROOT / "config" / "conditions.yaml"
MASTER_PATH = ROOT / "data" / "curated" / "meor_genes.tsv"
FALLBACK_PATH = ROOT / "data" / "curated" / "reference" / "genera_physiology.tsv"
OUT_PATH = ROOT / "data" / "curated" / "organisms.tsv"

# How many BacDive strains to aggregate per taxon. Enough to see past the
# noisy single-strain records, small enough to keep the run quick.
MAX_RECORDS_PER_TAXON = 40

TIER_CONFIDENCE = {
    "bacdive_species": "high",
    "bacdive_genus": "medium",
    "curated_genus_fallback": "medium",
    "inferred_default": "low",
}
CONFIDENCE_ORDER = ["low", "medium", "high"]


# ----------------------------------------------------------------------
#  Name handling
# ----------------------------------------------------------------------

_EPITHET = re.compile(r"^[a-z][a-z\-]{2,}$")


def split_organism(name: str) -> tuple[str, str | None]:
    """"Pantoea ananatis LMG 5342" -> ("Pantoea", "ananatis")."""
    tokens = re.split(r"[\s,]+", name.strip())
    tokens = [t for t in tokens if t]
    if not tokens:
        return "", None

    genus = tokens[0]
    species = None
    if len(tokens) > 1 and _EPITHET.match(tokens[1]):
        species = tokens[1]
    return genus, species


def _record_matches_species(record: dict, epithet: str) -> bool:
    """True when a BacDive record really describes the requested epithet."""
    taxonomy = record.get("Name and taxonomic classification", {}) or {}
    text = " ".join(
        str(taxonomy.get(key) or "")
        for key in ("species", "full scientific name", "subspecies", "strain designation")
    )
    return re.search(rf"\b{re.escape(epithet)}\b", text, re.IGNORECASE) is not None


# ----------------------------------------------------------------------
#  Curated fallback
# ----------------------------------------------------------------------


def load_fallback() -> dict[str, tuple[Condition, str]]:
    """genus -> (Condition, source string) from the curated table."""
    table: dict[str, tuple[Condition, str]] = {}
    if not FALLBACK_PATH.exists():
        return table

    with FALLBACK_PATH.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        expected = len(reader.fieldnames or [])
        for row in reader:
            # DictReader parks overflow in the None key and leaves missing
            # columns as None; either way the row is malformed and a silent
            # shift would attach the wrong physiology to a genus.
            if None in row or any(v is None for v in row.values()):
                raise ValueError(
                    f"{FALLBACK_PATH.name}: row does not have {expected} columns: {row}"
                )
            genus = (row.get("genus") or "").strip()
            if not genus:
                continue

            def number(key: str) -> float | None:
                raw = (row.get(key) or "").strip()
                try:
                    return float(raw) if raw else None
                except ValueError:
                    return None

            condition = Condition(
                thermal_class=(row.get("thermal_class") or "").strip() or None,
                t_opt_c=number("t_opt_c"),
                t_min_c=number("t_min_c"),
                t_max_c=number("t_max_c"),
                salinity_class=(row.get("salinity_class") or "").strip() or None,
                nacl_opt_pct=number("nacl_opt_pct"),
                nacl_max_pct=number("nacl_max_pct"),
                oxygen_class=(row.get("oxygen_class") or "").strip() or None,
            )
            source = (row.get("source") or "").strip() or "curated genus table"
            table[genus.lower()] = (condition, source)
    return table


# ----------------------------------------------------------------------
#  Cascade
# ----------------------------------------------------------------------


class Resolved:
    def __init__(self) -> None:
        self.condition = Condition()
        self.sources: dict[str, str | None] = {
            "thermal": None,
            "salinity": None,
            "oxygen": None,
        }
        self.source_text: dict[str, str] = {}
        self.notes: list[str] = []

    def apply(self, other: Condition | None, tier: str, text: str = "") -> None:
        if other is None:
            return
        adopted = self.condition.merge_missing_from(other)
        for axis in adopted:
            self.sources[axis] = tier
            self.source_text[axis] = text
        self.condition.notes.extend(other.notes)

    @property
    def weakest_tier(self) -> str:
        tiers = [t for t in self.sources.values() if t]
        if not tiers:
            return "inferred_default"
        # The row is only as trustworthy as its least reliable axis.
        return min(tiers, key=lambda t: CONFIDENCE_ORDER.index(TIER_CONFIDENCE[t]))

    @property
    def confidence(self) -> str:
        return TIER_CONFIDENCE[self.weakest_tier]


def resolve_organism(
    organism: str,
    oxygen_mapping: dict[str, str],
    fallback: dict[str, tuple[Condition, str]],
    defaults: dict[str, str | None],
    *,
    quiet: bool = False,
) -> dict:
    genus, species = split_organism(organism)
    resolved = Resolved()
    stats = {"n_species_records": 0, "n_genus_records": 0}

    # --- tier 1: BacDive species -------------------------------------
    if genus and species:
        try:
            species_ids = bacdive.taxon_ids(genus, species)
            if not species_ids:
                # Some epithets are indexed with a capital initial.
                species_ids = bacdive.taxon_ids(genus, species.capitalize())
            if species_ids:
                records = bacdive.fetch(species_ids[:MAX_RECORDS_PER_TAXON])
                matched = {
                    key: record
                    for key, record in records.items()
                    if _record_matches_species(record, species)
                }
                if matched:
                    stats["n_species_records"] = len(matched)
                    resolved.apply(
                        condition_from_records(matched, oxygen_mapping),
                        "bacdive_species",
                        "BacDive v2 API (2026)",
                    )
                elif records:
                    # Guard against the taxon endpoint answering loosely:
                    # a record that is not this species must never be used.
                    resolved.notes.append(
                        f"BacDive returned {len(records)} record(s) for "
                        f"{genus} {species}, none matching the epithet"
                    )
        except bacdive.BacDiveError as exc:
            resolved.notes.append(f"species lookup failed: {exc}")

    # --- tier 2: curated genus table ---------------------------------
    # Tried before genus-level BacDive data on purpose: aggregating every
    # strain of a genus mixes species with different optima (the classical
    # failure is calling Burkholderia mallei a psychrotolerant because some
    # other Burkholderia grows at 5 degC). A hand-checked genus description
    # is the better guess.
    if genus:
        entry = fallback.get(genus.lower())
        if entry:
            resolved.apply(entry[0], "curated_genus_fallback", entry[1])

    # --- tier 3: BacDive genus ---------------------------------------
    if genus and any(source is None for source in resolved.sources.values()):
        try:
            genus_ids = bacdive.taxon_ids(genus)
            if genus_ids:
                records = bacdive.fetch(genus_ids[:MAX_RECORDS_PER_TAXON])
                stats["n_genus_records"] = len(records)
                resolved.apply(
                    condition_from_records(records, oxygen_mapping),
                    "bacdive_genus",
                    "BacDive v2 API (2026), genus-level",
                )
        except bacdive.BacDiveError as exc:
            resolved.notes.append(f"genus lookup failed: {exc}")

    # --- tier 4: vocabulary default ----------------------------------
    for axis in ("thermal", "salinity"):
        attribute = f"{axis}_class"
        if getattr(resolved.condition, attribute) is None and defaults.get(axis):
            setattr(resolved.condition, attribute, defaults[axis])
            resolved.sources[axis] = "inferred_default"
            resolved.source_text[axis] = "config/conditions.yaml default"

    condition = resolved.condition
    if not quiet:
        print(
            f"  {organism:<38} {condition.thermal_class or '-':<16} "
            f"{condition.salinity_class or '-':<22} {condition.oxygen_class or '-':<22} "
            f"[{resolved.confidence}]"
        )

    return {
        "organism": organism,
        "genus": genus,
        "species": species or "",
        "n_species_records": stats["n_species_records"],
        "n_genus_records": stats["n_genus_records"],
        "thermal_class": condition.thermal_class or "",
        "t_opt_c": _num(condition.t_opt_c),
        "t_min_c": _num(condition.t_min_c),
        "t_max_c": _num(condition.t_max_c),
        "thermal_source": resolved.sources["thermal"] or "",
        "salinity_class": condition.salinity_class or "",
        "nacl_opt_pct": _num(condition.nacl_opt_pct),
        "nacl_max_pct": _num(condition.nacl_max_pct),
        "salinity_source": resolved.sources["salinity"] or "",
        "oxygen_class": condition.oxygen_class or "",
        "oxygen_raw": condition.oxygen_raw,
        "oxygen_source": resolved.sources["oxygen"] or "",
        "evidence": resolved.weakest_tier,
        "confidence": resolved.confidence,
        "source": "; ".join(
            f"{axis}={resolved.source_text.get(axis, '')}"
            for axis in ("thermal", "salinity", "oxygen")
            if resolved.sources.get(axis)
        ),
        "notes": " | ".join(dict.fromkeys(resolved.notes)),
    }


def _num(value: float | None) -> str:
    if value is None:
        return ""
    return f"{value:g}"


# ----------------------------------------------------------------------
#  Entry point
# ----------------------------------------------------------------------


def master_organisms() -> list[str]:
    seen: dict[str, None] = {}
    with MASTER_PATH.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            name = (row.get("source_organism") or "").strip()
            if name:
                seen.setdefault(name, None)
    return list(seen)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", help="process only organisms whose name contains this")
    parser.add_argument("--out", type=pathlib.Path, default=OUT_PATH)
    args = parser.parse_args()

    config = yaml.safe_load(CONFIG_PATH.read_text(encoding="utf-8"))
    oxygen_mapping = config["oxygen"].get("bacdive_values") or {}
    defaults = {
        "thermal": config["thermal"].get("default"),
        "salinity": config["salinity"].get("default"),
    }
    fallback = load_fallback()

    organisms = master_organisms()
    if args.only:
        organisms = [o for o in organisms if args.only.lower() in o.lower()]

    print(f"annotating {len(organisms)} organism(s)")
    print(f"  {'organism':<38} {'thermal':<16} {'salinity':<22} {'oxygen':<22} [confidence]")
    print("  " + "-" * 116)

    rows = []
    for organism in organisms:
        rows.append(
            resolve_organism(organism, oxygen_mapping, fallback, defaults)
        )

    columns = list(rows[0].keys()) if rows else []
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    by_confidence: dict[str, int] = {}
    for row in rows:
        by_confidence[row["confidence"]] = by_confidence.get(row["confidence"], 0) + 1

    print()
    try:
        shown = args.out.relative_to(ROOT)
    except ValueError:
        shown = args.out
    print(f"wrote {len(rows)} row(s) -> {shown}")
    for level in reversed(CONFIDENCE_ORDER):
        if level in by_confidence:
            print(f"  confidence {level:<7}: {by_confidence[level]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
