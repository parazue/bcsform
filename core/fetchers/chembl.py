"""ChEMBL. CC-BY-SA 3.0, so results are queried live and cached per session
only; nothing from here is written into a shipped data file."""
from __future__ import annotations

from typing import Any

from core import cache, security
from core.properties import PropertyRecord

BASE = "https://www.ebi.ac.uk/chembl/api/data"
SESSION_TTL = 3600       # one hour, not the thirty-day default


def _safe_float(value: Any) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return None if number != number else number


def lookup(inchikey: str) -> dict | None:
    key = security.validate_inchikey(inchikey)
    cached = cache.get("chembl-mol", key, SESSION_TTL)
    if cached is not None:
        return cached or None
    result = security.get_json(
        f"{BASE}/molecule.json",
        params={"molecule_structures__standard_inchi_key": key, "limit": 1},
    )
    if not result.ok or not isinstance(result.data, dict):
        return None
    molecules = result.data.get("molecules", [])
    record = molecules[0] if molecules else {}
    cache.put("chembl-mol", key, record)
    return record or None


def properties(inchikey: str) -> list[PropertyRecord]:
    molecule = lookup(inchikey)
    if not molecule:
        return []
    records: list[PropertyRecord] = []
    props = molecule.get("molecule_properties") or {}

    alogp = _safe_float(props.get("alogp"))
    if alogp is not None:
        records.append(PropertyRecord("logp", alogp, "", "ChEMBL ALogP", "curated"))

    acd_logd = _safe_float(props.get("cx_logd"))
    if acd_logd is not None:
        records.append(PropertyRecord("logd74", acd_logd, "", "ChEMBL", "curated"))

    for field, name in (("cx_most_apka", "pka_acidic"), ("cx_most_bpka", "pka_basic")):
        value = _safe_float(props.get(field))
        if value is not None and 0 <= value <= 16:
            records.append(PropertyRecord(name, value, "", "ChEMBL", "curated"))

    phase = molecule.get("max_phase")
    if phase is not None:
        records.append(PropertyRecord("max_phase", phase, "", "ChEMBL", "curated"))

    return records
