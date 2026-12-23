"""Evaluate the YAML rule base against one compound.

Returns strategies that fit and, just as importantly, the ones that were
rejected with the reason. The rule base is data, not code: it is loaded
with yaml.safe_load and every condition key is checked against a known set,
so an edited rules file cannot execute anything.
"""
from __future__ import annotations

import os
from dataclasses import dataclass, field
from functools import lru_cache
from typing import Any

import yaml

from core.classify import Classification
from core.properties import PropertySet

RULES_PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                          "rules", "strategies.yaml")

# Only these condition keys are honoured. An unknown key is ignored and
# reported rather than silently treated as a match.
CONDITION_KEYS = frozenset({
    "bcs", "dcs", "failure_mode", "min_logp", "max_logp", "min_melting",
    "max_melting", "max_dose_mg", "min_dose_number", "requires", "ionisable",
})

# Property names any one of which shows an ionisable centre.
IONISABLE_KEYS = ("pka", "pka_acidic", "pka_basic")

CATEGORY_ORDER = {
    "conventional": 0, "solubility": 1, "dissolution_rate": 2,
    "permeability": 3, "route": 4,
}


@dataclass
class Strategy:
    id: str
    name: str
    category: str
    mechanism: str
    enhancement: str = ""
    equipment: str = ""
    scale_up_risk: str = ""
    cost: str = ""
    precedent: str = ""
    watch: str = ""
    score: float = 0.0
    reasons: list[str] = field(default_factory=list)


@dataclass
class Rejection:
    id: str
    name: str
    reason: str


@lru_cache(maxsize=1)
def load_rules(path: str = RULES_PATH) -> list[dict]:
    with open(path, "r", encoding="utf-8") as handle:
        document = yaml.safe_load(handle)
    if not isinstance(document, dict):
        return []
    strategies = document.get("strategies", [])
    return [s for s in strategies if isinstance(s, dict) and s.get("id")]


def _as_list(value: Any) -> list[str]:
    if value is None:
        return []
    if isinstance(value, str):
        return [value]
    if isinstance(value, list):
        return [str(v) for v in value]
    return []


def _number(value: Any) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return None if number != number else number


def _matches(condition: dict, classification: Classification,
             properties: PropertySet, dose_mg: float) -> tuple[bool, list[str]]:
    """Return whether the condition holds, and the reasons it did."""
    if not isinstance(condition, dict):
        return False, []
    reasons: list[str] = []

    for key in condition:
        if key not in CONDITION_KEYS:
            return False, [f"rule uses unknown condition {key!r}"]

    allowed_bcs = _as_list(condition.get("bcs"))
    if allowed_bcs:
        if classification.bcs not in allowed_bcs:
            return False, []
        reasons.append(f"BCS {classification.bcs}")

    allowed_dcs = _as_list(condition.get("dcs"))
    if allowed_dcs:
        if classification.dcs not in allowed_dcs:
            return False, []
        reasons.append(f"DCS {classification.dcs}")

    allowed_mode = _as_list(condition.get("failure_mode"))
    if allowed_mode:
        if classification.failure_mode not in allowed_mode:
            return False, []
        reasons.append(classification.failure_mode)

    logp = _number(properties.value("logp"))
    min_logp = _number(condition.get("min_logp"))
    if min_logp is not None:
        if logp is None or logp < min_logp:
            return False, []
        reasons.append(f"logP {logp:.1f} at or above {min_logp:g}")
    max_logp = _number(condition.get("max_logp"))
    if max_logp is not None:
        if logp is None or logp > max_logp:
            return False, []
        reasons.append(f"logP {logp:.1f} at or below {max_logp:g}")

    melting = _number(properties.value("melting_point"))
    min_melting = _number(condition.get("min_melting"))
    if min_melting is not None:
        if melting is None or melting < min_melting:
            return False, []
        reasons.append(f"melting point {melting:.0f} C")
    max_melting = _number(condition.get("max_melting"))
    if max_melting is not None:
        if melting is None or melting > max_melting:
            return False, []
        reasons.append(f"melting point {melting:.0f} C")

    max_dose = _number(condition.get("max_dose_mg"))
    if max_dose is not None:
        if dose_mg > max_dose:
            return False, []
        reasons.append(f"dose {dose_mg:g} mg within {max_dose:g} mg")

    min_d0 = _number(condition.get("min_dose_number"))
    if min_d0 is not None:
        d0 = classification.dose_number
        if d0 is None or d0 < min_d0:
            return False, []
        reasons.append(f"Dose Number {d0:.1f}")

    if "ionisable" in condition:
        wants_ionisable = bool(condition["ionisable"])
        has_pka = any(key in properties for key in IONISABLE_KEYS)
        if has_pka != wants_ionisable:
            return False, []
        reasons.append("has an ionisable centre" if wants_ionisable
                       else "no ionisable centre found")

    for name in _as_list(condition.get("requires")):
        if name not in properties:
            return False, []

    return True, reasons


def _score(rule: dict, classification: Classification,
           properties: PropertySet, dose_mg: float) -> float:
    """Feasibility score. Higher is a better fit for this molecule."""
    score = 50.0
    risk = {"low": 15.0, "medium": 5.0, "high": -10.0}
    score += risk.get(str(rule.get("scale_up_risk", "")), 0.0)
    score += {"low": 10.0, "medium": 3.0, "high": -5.0}.get(
        str(rule.get("cost", "")), 0.0)

    precedent = str(rule.get("precedent", "")).lower()
    if "ubiquitous" in precedent or "widely" in precedent or "many" in precedent:
        score += 12.0
    elif "established" in precedent or "several" in precedent:
        score += 8.0
    elif "small number" in precedent:
        score += 2.0

    category = str(rule.get("category", ""))
    limiting = classification.limiting_factor
    if limiting == "dissolution rate" and category == "dissolution_rate":
        score += 20.0
    if limiting == "equilibrium solubility" and category == "solubility":
        score += 20.0
    if limiting == "permeability" and category == "permeability":
        score += 20.0
    if limiting == "none" and category == "conventional":
        score += 30.0

    # A grease ball responds to a lipid vehicle; brick dust does not.
    if classification.failure_mode == "grease ball" and rule.get("id") == "lipid_system":
        score += 10.0
    if classification.failure_mode == "brick dust" and rule.get("id") == "lipid_system":
        score -= 15.0
    if (classification.failure_mode.startswith("brick")
            and rule.get("id") == "amorphous_solid_dispersion"):
        score += 10.0

    return round(score, 1)


def recommend(classification: Classification, properties: PropertySet,
              dose_mg: float) -> tuple[list[Strategy], list[Rejection]]:
    accepted: list[Strategy] = []
    rejected: list[Rejection] = []

    for rule in load_rules():
        name = str(rule.get("name", rule["id"]))

        reject_when = rule.get("reject_when")
        if isinstance(reject_when, dict):
            hit, _ = _matches(reject_when, classification, properties, dose_mg)
            if hit:
                rejected.append(Rejection(
                    str(rule["id"]), name,
                    str(rule.get("reject_reason", "Excluded by the rule base.")).strip()))
                continue

        fits, reasons = _matches(rule.get("when", {}), classification,
                                 properties, dose_mg)
        if not fits:
            continue

        accepted.append(Strategy(
            id=str(rule["id"]),
            name=name,
            category=str(rule.get("category", "")),
            mechanism=str(rule.get("mechanism", "")).strip(),
            enhancement=str(rule.get("enhancement", "")).strip(),
            equipment=str(rule.get("equipment", "")).strip(),
            scale_up_risk=str(rule.get("scale_up_risk", "")),
            cost=str(rule.get("cost", "")),
            precedent=str(rule.get("precedent", "")).strip(),
            watch=str(rule.get("watch", "")).strip(),
            score=_score(rule, classification, properties, dose_mg),
            reasons=reasons,
        ))

    accepted.sort(key=lambda s: (-s.score, CATEGORY_ORDER.get(s.category, 9), s.name))
    rejected.sort(key=lambda r: r.name)
    return accepted, rejected
