"""Polymer, solvent and compatibility screening.

Hansen distance, Flory-Huggins interaction parameter and Gordon-Taylor
blend Tg are computed here. The polymer and solvent parameters shipped in
data/ are literature-typical values for the named grade, not measurements
on the user's lot, and every result says so.
"""
from __future__ import annotations

import csv
import math
import os
from dataclasses import dataclass
from functools import lru_cache

import yaml

from core.predictors import descriptors

DATA_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                        "data")

GAS_CONSTANT = 8.314          # J / mol K
ROOM_TEMPERATURE = 298.15     # K

# A Hansen distance below this is conventionally read as likely miscible;
# above the upper mark, immiscible. Between them is the uncertain band.
MISCIBLE_BELOW = 7.0
IMMISCIBLE_ABOVE = 10.0


@dataclass
class PolymerFit:
    name: str
    grade: str
    distance: float
    blend_tg: float | None
    max_drug_load: int
    verdict: str
    ph_dependent: bool
    role: str
    notes: str


@dataclass
class SolventFit:
    name: str
    distance: float
    bp_c: float
    ich_class: str
    verdict: str
    process: str
    notes: str


@lru_cache(maxsize=1)
def polymers() -> list[dict]:
    with open(os.path.join(DATA_DIR, "polymers.csv"), newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


@lru_cache(maxsize=1)
def solvents() -> list[dict]:
    with open(os.path.join(DATA_DIR, "solvents.csv"), newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


@lru_cache(maxsize=1)
def interactions() -> list[dict]:
    path = os.path.join(DATA_DIR, "compatibility.yaml")
    with open(path, "r", encoding="utf-8") as fh:
        document = yaml.safe_load(fh)
    if not isinstance(document, dict):
        return []
    return [i for i in document.get("interactions", []) if isinstance(i, dict)]


def hansen_distance(a: tuple[float, float, float],
                    b: tuple[float, float, float]) -> float:
    """Ra, the Hansen distance. The factor of 4 on the dispersive term is
    part of the original formulation, not an arbitrary weight."""
    return math.sqrt(4 * (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def split_hildebrand(total: float) -> tuple[float, float, float]:
    """Approximate Hansen components from a total solubility parameter.

    Used only when group-contribution components are unavailable. The split
    assumes a typical small-molecule drug ratio and is clearly an estimate.
    """
    dd = total * 0.80
    dp = total * 0.38
    dh = total * 0.42
    scale = total / math.sqrt(dd * dd + dp * dp + dh * dh)
    return dd * scale, dp * scale, dh * scale


def gordon_taylor(tg_drug_c: float, tg_polymer_c: float, drug_fraction: float,
                  k: float = 0.5) -> float | None:
    """Blend glass transition in degrees C. Weights are mass fractions."""
    if not 0.0 <= drug_fraction <= 1.0:
        return None
    tg_d = tg_drug_c + 273.15
    tg_p = tg_polymer_c + 273.15
    if tg_d <= 0 or tg_p <= 0:
        return None
    w1, w2 = drug_fraction, 1.0 - drug_fraction
    denominator = w1 + k * w2
    if denominator <= 0:
        return None
    return ((w1 * tg_d + k * w2 * tg_p) / denominator) - 273.15


def estimate_tg_from_melting(melting_c: float) -> float:
    """Tg is commonly about two thirds of Tm on the absolute scale."""
    return ((melting_c + 273.15) * 2.0 / 3.0) - 273.15


def flory_huggins(drug_delta: float, polymer_delta: float,
                  molar_volume: float = 200.0,
                  temperature: float = ROOM_TEMPERATURE) -> float:
    """chi from the solubility parameter difference. Lower is more miscible."""
    difference = (drug_delta - polymer_delta) ** 2
    return (molar_volume * difference * 1e6) / (GAS_CONSTANT * temperature) / 1e6


def screen_polymers(smiles: str, melting_c: float | None,
                    drug_hansen: tuple[float, float, float] | None = None,
                    drug_load: float = 0.25) -> list[PolymerFit]:
    """Rank carriers for an amorphous dispersion."""
    if drug_hansen is None:
        record = descriptors.hildebrand(smiles)
        if record is None:
            return []
        drug_hansen = split_hildebrand(float(record.value))

    drug_tg = estimate_tg_from_melting(melting_c) if melting_c is not None else None

    fits: list[PolymerFit] = []
    for row in polymers():
        try:
            polymer_hansen = (float(row["dd"]), float(row["dp"]), float(row["dh"]))
            tg_polymer = float(row["tg_c"])
        except (KeyError, ValueError):
            continue
        distance = hansen_distance(drug_hansen, polymer_hansen)

        if distance < MISCIBLE_BELOW:
            verdict, load = "likely miscible", 40
        elif distance < IMMISCIBLE_ABOVE:
            verdict, load = "uncertain", 25
        else:
            verdict, load = "unlikely to be miscible", 10

        blend_tg = None
        if drug_tg is not None:
            blend_tg = gordon_taylor(drug_tg, tg_polymer, drug_load)
            # A blend that does not sit at least 50 C above storage will
            # not survive accelerated stability.
            if blend_tg is not None and blend_tg < 50:
                verdict = "miscible but Tg too low" if distance < IMMISCIBLE_ABOVE else verdict
                load = min(load, 15)

        fits.append(PolymerFit(
            name=row.get("name", ""),
            grade=row.get("grade", ""),
            distance=round(distance, 2),
            blend_tg=None if blend_tg is None else round(blend_tg, 1),
            max_drug_load=load,
            verdict=verdict,
            ph_dependent=str(row.get("ph_dependent", "")).lower() == "yes",
            role=row.get("role", ""),
            notes=row.get("notes", ""),
        ))

    fits.sort(key=lambda f: f.distance)
    return fits


def screen_solvents(smiles: str,
                    drug_hansen: tuple[float, float, float] | None = None
                    ) -> list[SolventFit]:
    if drug_hansen is None:
        record = descriptors.hildebrand(smiles)
        if record is None:
            return []
        drug_hansen = split_hildebrand(float(record.value))

    fits: list[SolventFit] = []
    for row in solvents():
        try:
            solvent_hansen = (float(row["dd"]), float(row["dp"]), float(row["dh"]))
            bp = float(row["bp_c"])
        except (KeyError, ValueError):
            continue
        distance = hansen_distance(drug_hansen, solvent_hansen)

        if distance < 8:
            verdict = "good solvent"
        elif distance < 13:
            verdict = "partial solvent"
        else:
            verdict = "poor solvent"

        if bp <= 80:
            process = "suits spray drying"
        elif bp <= 120:
            process = "spray drying with a higher outlet temperature"
        else:
            process = "hard to remove; residual solvent risk"

        ich = str(row.get("ich_class", ""))
        if ich == "2":
            process += "; ICH Class 2 limit applies"

        fits.append(SolventFit(
            name=row.get("name", ""),
            distance=round(distance, 2),
            bp_c=bp,
            ich_class=ich,
            verdict=verdict,
            process=process,
            notes=row.get("notes", ""),
        ))

    fits.sort(key=lambda f: (f.distance, f.bp_c))
    return fits


def required_hlb(logp: float | None) -> float | None:
    """Rough required HLB for an oil-in-water system carrying this drug."""
    if logp is None:
        return None
    # More lipophilic actives sit in more lipophilic oil phases, which need
    # a lower HLB surfactant blend.
    value = 15.0 - 1.1 * float(logp)
    return round(min(18.0, max(4.0, value)), 1)


def surfactant_blend(target_hlb: float, hlb_a: float, hlb_b: float
                     ) -> tuple[float, float] | None:
    """Mass fractions of two surfactants giving the target HLB."""
    if hlb_a == hlb_b:
        return None
    fraction_a = (target_hlb - hlb_b) / (hlb_a - hlb_b)
    if not 0.0 <= fraction_a <= 1.0:
        return None
    return round(fraction_a, 3), round(1.0 - fraction_a, 3)


def check_compatibility(smiles: str) -> list[dict]:
    """Flag known interaction classes present in this molecule."""
    flags: list[dict] = []
    for entry in interactions():
        smarts = entry.get("smarts")
        if not isinstance(smarts, str):
            continue
        if descriptors.has_functional_group(smiles, smarts):
            flags.append({
                "id": entry.get("id", ""),
                "group": entry.get("group", ""),
                "excipients": entry.get("excipients", []),
                "effect": str(entry.get("effect", "")).strip(),
                "severity": entry.get("severity", "low"),
                "confirm": str(entry.get("confirm", "")).strip(),
                "fix": str(entry.get("fix", "")).strip(),
            })
    order = {"high": 0, "medium": 1, "low": 2}
    flags.sort(key=lambda f: order.get(str(f["severity"]), 3))
    return flags


def salt_or_cocrystal(pka_acidic: float | None, pka_basic: float | None
                      ) -> dict:
    """Apply the delta-pKa rule against typical counterion strengths."""
    # Hydrochloride pKa about -6, sodium hydroxide about 15.7. A difference
    # above 3 favours a salt; below 1 favours a cocrystal.
    verdict, reason = "unclear", ""
    if pka_basic is not None and pka_basic >= 4:
        verdict = "salt"
        reason = (f"Basic pKa {pka_basic:.1f} gives a large difference against "
                  "a strong acid counterion, so a salt should form and be stable.")
    elif pka_acidic is not None and pka_acidic <= 4:
        verdict = "salt"
        reason = (f"Acidic pKa {pka_acidic:.1f} supports a stable salt with a "
                  "basic counterion such as sodium or meglumine.")
    elif pka_basic is not None and pka_basic < 2 and pka_acidic is None:
        verdict = "cocrystal"
        reason = ("The molecule is too weakly basic to form a stable salt, so a "
                  "cocrystal with a neutral coformer is the route to try.")
    elif pka_acidic is None and pka_basic is None:
        verdict = "cocrystal"
        reason = ("No ionisable centre was found, so salt formation is not "
                  "available and a cocrystal is the alternative.")
    return {"verdict": verdict, "reason": reason}
