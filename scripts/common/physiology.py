"""Turn raw BacDive strain records into thermal / salinity / oxygen classes.

BacDive is deliberately free-form: the same fact can be a dict or a list,
values are strings such as "30-45" or "0-6 %", and most fields are simply
absent for most strains. This module absorbs that mess and emits a single
:class:`Condition` per taxon.

Nothing here talks to the network - feed it records already fetched with
:mod:`scripts.common.bacdive`.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

# ----------------------------------------------------------------------
#  Generic helpers
# ----------------------------------------------------------------------

_RANGE = re.compile(r"(-?\d+(?:\.\d+)?)\s*(?:-|to)\s*(-?\d+(?:\.\d+)?)")
_ANY_NUMBER = re.compile(r"-?\d+(?:\.\d+)?")
_TRAILING_UNIT = re.compile(
    r"\b(percent|w/v|wt/vol|vol/vol|g/l|%)", re.IGNORECASE
)


def as_list(value: object) -> list:
    """BacDive returns a bare object for one observation and a list for many."""
    if value is None:
        return []
    if isinstance(value, list):
        return value
    return [value]


def parse_number_range(text: object) -> tuple[float, float] | None:
    """Parse BacDive's free-text values into a (low, high) span.

        "37"      -> (37.0, 37.0)
        "30-45"   -> (30.0, 45.0)     the hyphen is a range separator
        "0-6 %"   -> (0.0, 6.0)       trailing units are stripped
        ">10 %"   -> (10.0, 10.0)     open bounds are collapsed onto the value
        "-5"      -> (-5.0, -5.0)     a genuine minus sign is kept
    """
    if text is None:
        return None

    cleaned = str(text).replace("–", "-").replace("—", "-").replace("−", "-")
    cleaned = _TRAILING_UNIT.sub(" ", cleaned)

    match = _RANGE.search(cleaned)
    if match:
        low, high = float(match.group(1)), float(match.group(2))
        return (min(low, high), max(low, high))

    match = _ANY_NUMBER.search(cleaned)
    if match:
        value = float(match.group(0))
        return (value, value)
    return None


def _has(text: object, *needles: str) -> bool:
    low = str(text or "").lower()
    return any(needle in low for needle in needles)


def _is_negative(value: object) -> bool:
    """BacDive writes growth as 'positive' / 'negative' / 'no' / ''."""
    low = str(value or "").strip().lower()
    if not low:
        return False
    return low.startswith("no") or "negative" in low or low in {"-", "absent", "false"}


# ----------------------------------------------------------------------
#  Per-axis extraction from one record
# ----------------------------------------------------------------------


@dataclass
class TempObservation:
    low: float
    high: float
    is_optimum: bool
    grows: bool


def temperature_observations(record: dict) -> list[TempObservation]:
    """Pull every growth-temperature observation out of one BacDive record."""
    entries = as_list(record.get("Culture and growth conditions", {}).get("culture temp"))
    observations: list[TempObservation] = []

    for entry in entries:
        if not isinstance(entry, dict):
            continue
        span = parse_number_range(entry.get("temperature"))
        if span is None:
            continue
        grows = not _is_negative(entry.get("growth"))
        observations.append(
            TempObservation(
                low=span[0],
                high=span[1],
                is_optimum=_has(entry.get("type"), "optimum"),
                grows=grows,
            )
        )

    return observations


def oxygen_values(record: dict) -> list[str]:
    """Raw 'oxygen tolerance' strings from one record."""
    entries = as_list(
        record.get("Physiology and metabolism", {}).get("oxygen tolerance")
    )
    values = []
    for entry in entries:
        if isinstance(entry, dict):
            value = entry.get("oxygen tolerance")
            if value:
                values.append(str(value).strip())
    return values


@dataclass
class HalophilyObservation:
    low: float
    high: float
    grows: bool
    is_optimum: bool


def halophily_observations(record: dict) -> list[HalophilyObservation]:
    """NaCl growth observations (as % w/v) from one record."""
    entries = as_list(record.get("Physiology and metabolism", {}).get("halophily"))
    observations: list[HalophilyObservation] = []

    for entry in entries:
        if not isinstance(entry, dict):
            continue
        if not _has(entry.get("salt"), "nacl", "sodium chloride"):
            continue
        span = parse_number_range(entry.get("concentration"))
        if span is None:
            continue
        observations.append(
            HalophilyObservation(
                low=span[0],
                high=span[1],
                grows=not _is_negative(entry.get("growth")),
                is_optimum=_has(entry.get("tested relation"), "optim"),
            )
        )

    return observations


# ----------------------------------------------------------------------
#  Classification
# ----------------------------------------------------------------------


def classify_thermal(t_opt: float | None, t_min: float | None = None) -> str | None:
    """Thermal class from the optimum growth temperature.

    A cold-adapted organism that still grows optimally above 20 degC is a
    psychrotolerant, not a psychrophile - the classical distinction
    (grows at <= 5 degC, optimum > 20 degC).
    """
    if t_opt is None:
        return None
    if t_opt <= 15:
        return "psychrophile"
    if t_min is not None and t_min <= 5 and t_opt > 20:
        return "psychrotolerant"
    if t_opt <= 20:
        return "psychrotolerant"
    if t_opt <= 45:
        return "mesophile"
    if t_opt <= 80:
        return "thermophile"
    return "hyperthermophile"


def classify_salinity(
    nacl_opt: float | None, nacl_max: float | None
) -> str | None:
    """Salinity class.

    Kushner's scheme keys on the *optimum* NaCl concentration. BacDive
    almost never reports an optimum, only the tested growth range, and
    tolerating salt is not the same as needing it: an organism that merely
    withstands 10 % NaCl is halotolerant, not moderately halophilic.
    So without a measured optimum we never claim halophily.
    """
    if nacl_opt is not None:
        if nacl_opt < 1.0:
            if nacl_max is not None and nacl_max >= 3.0:
                return "halotolerant"
            return "non_halophilic"
        if nacl_opt < 3.0:
            return "slightly_halophilic"
        if nacl_opt < 8.0:
            return "moderately_halophilic"
        return "extremely_halophilic"

    if nacl_max is None:
        return None
    return "non_halophilic" if nacl_max < 3.0 else "halotolerant"


def normalize_oxygen(value: str | None, mapping: dict[str, str]) -> str | None:
    if not value:
        return None
    low = value.strip().lower()
    if low in mapping:
        return mapping[low]
    # Tolerate unseen phrasing: match the longest known key contained in it.
    for key in sorted(mapping, key=len, reverse=True):
        if key in low:
            return mapping[key]
    return None


# ----------------------------------------------------------------------
#  Aggregation across many records of one taxon
# ----------------------------------------------------------------------


@dataclass
class Condition:
    thermal_class: str | None = None
    t_opt_c: float | None = None
    t_min_c: float | None = None
    t_max_c: float | None = None
    salinity_class: str | None = None
    nacl_opt_pct: float | None = None
    nacl_max_pct: float | None = None
    oxygen_class: str | None = None
    oxygen_raw: str = ""
    n_records: int = 0
    n_temp_obs: int = 0
    n_nacl_obs: int = 0
    n_oxygen_obs: int = 0
    notes: list[str] = field(default_factory=list)

    @property
    def has_any(self) -> bool:
        return any((self.thermal_class, self.salinity_class, self.oxygen_class))

    def merge_missing_from(self, other: "Condition") -> list[str]:
        """Fill axes that are still empty from another Condition.

        Returns the names of the axes that were actually adopted, so the
        caller can record which evidence tier contributed what.
        """
        adopted: list[str] = []

        if self.thermal_class is None and other.thermal_class is not None:
            self.thermal_class = other.thermal_class
            self.t_opt_c = other.t_opt_c
            self.t_min_c = other.t_min_c
            self.t_max_c = other.t_max_c
            adopted.append("thermal")

        if self.salinity_class is None and other.salinity_class is not None:
            self.salinity_class = other.salinity_class
            self.nacl_opt_pct = other.nacl_opt_pct
            self.nacl_max_pct = other.nacl_max_pct
            adopted.append("salinity")

        if self.oxygen_class is None and other.oxygen_class is not None:
            self.oxygen_class = other.oxygen_class
            self.oxygen_raw = other.oxygen_raw
            adopted.append("oxygen")

        return adopted


def condition_from_records(
    records: dict[str, dict], oxygen_mapping: dict[str, str] | None = None
) -> Condition:
    """Aggregate all strains of one taxon into a single Condition."""
    oxygen_mapping = oxygen_mapping or {}
    conditions = Condition(n_records=len(records))

    temp_obs: list[TempObservation] = []
    hal_obs: list[HalophilyObservation] = []
    oxygen_counts: dict[str, int] = {}
    oxygen_seen: list[str] = []

    for record in records.values():
        temp_obs.extend(temperature_observations(record))
        hal_obs.extend(halophily_observations(record))
        for value in oxygen_values(record):
            oxygen_seen.append(value)
            normalized = normalize_oxygen(value, oxygen_mapping)
            if normalized:
                oxygen_counts[normalized] = oxygen_counts.get(normalized, 0) + 1

    conditions.n_temp_obs = len(temp_obs)
    conditions.n_nacl_obs = len(hal_obs)
    conditions.n_oxygen_obs = len(oxygen_seen)

    # --- thermal -----------------------------------------------------
    growing = [o for o in temp_obs if o.grows]
    optima = [o for o in temp_obs if o.is_optimum and o.grows]

    if growing:
        conditions.t_min_c = min(o.low for o in growing)
        conditions.t_max_c = max(o.high for o in growing)
    if optima:
        conditions.t_opt_c = round(
            sum((o.low + o.high) / 2 for o in optima) / len(optima), 1
        )
    elif growing:
        conditions.t_opt_c = round(
            (conditions.t_min_c + conditions.t_max_c) / 2, 1
        )
        conditions.notes.append("Topt estimated as midpoint of growth range")

    conditions.thermal_class = classify_thermal(
        conditions.t_opt_c, conditions.t_min_c
    )

    # --- salinity ----------------------------------------------------
    nacl_growing = [o for o in hal_obs if o.grows]
    nacl_optima = [o for o in hal_obs if o.grows and o.is_optimum]

    if nacl_growing:
        conditions.nacl_max_pct = round(max(o.high for o in nacl_growing), 1)
    if nacl_optima:
        conditions.nacl_opt_pct = round(
            sum((o.low + o.high) / 2 for o in nacl_optima) / len(nacl_optima), 1
        )

    conditions.salinity_class = classify_salinity(
        conditions.nacl_opt_pct, conditions.nacl_max_pct
    )

    # --- oxygen ------------------------------------------------------
    if oxygen_counts:
        best = max(oxygen_counts.items(), key=lambda kv: (kv[1], -len(kv[0])))
        conditions.oxygen_class = best[0]
    if oxygen_seen:
        conditions.oxygen_raw = "|".join(sorted(set(oxygen_seen)))

    return conditions
