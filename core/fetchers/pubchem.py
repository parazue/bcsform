"""PubChem PUG-REST and PUG-View. Public domain data, no key required."""
from __future__ import annotations

import re
from typing import Any

from core import cache, security
from core.properties import PropertyRecord

BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
VIEW = "https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound"

# PubChem renamed its SMILES properties in July 2025: CanonicalSMILES
# became ConnectivitySMILES and IsomericSMILES became AbsoluteSMILES.
# Asking for a name PubChem no longer serves yields no structure at all,
# which silently disables everything downstream of RDKit. We request the
# current names first and fall back to the legacy set, and when reading we
# accept whichever key is present.
_COMMON = ("MolecularFormula,MolecularWeight,InChI,InChIKey,XLogP,TPSA,"
           "HBondDonorCount,HBondAcceptorCount,RotatableBondCount,"
           "Complexity,Charge")
_PROPS_CURRENT = f"{_COMMON},SMILES,ConnectivitySMILES"
_PROPS_LEGACY = f"{_COMMON},CanonicalSMILES,IsomericSMILES"

# Read order: a stereochemically complete SMILES is preferred, then
# connectivity only, then the legacy spellings.
_SMILES_KEYS = ("SMILES", "AbsoluteSMILES", "IsomericSMILES",
                "ConnectivitySMILES", "CanonicalSMILES")


def _safe_float(value: Any) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    if number != number or number in (float("inf"), float("-inf")):
        return None
    return number


def resolve_cid(term: str, kind: str) -> int | None:
    """kind is one of name, smiles, inchikey, cas. Returns a CID or None."""
    if kind == "name":
        value = security.validate_name(term)
        path = f"{BASE}/compound/name/{_quote(value)}/cids/JSON"
    elif kind == "cas":
        value = security.validate_cas(term)
        path = f"{BASE}/compound/name/{_quote(value)}/cids/JSON"
    elif kind == "inchikey":
        value = security.validate_inchikey(term)
        path = f"{BASE}/compound/inchikey/{_quote(value)}/cids/JSON"
    elif kind == "smiles":
        value = security.validate_smiles(term)
        path = f"{BASE}/compound/smiles/{_quote(value)}/cids/JSON"
    else:
        raise security.ValidationError("Unknown identifier type.")

    cached = cache.get("pubchem-cid", f"{kind}:{value}")
    if cached is not None:
        return cached or None

    result = security.get_json(path)
    if not result.ok or not isinstance(result.data, dict):
        return None
    cids = result.data.get("IdentifierList", {}).get("CID", [])
    cid = int(cids[0]) if cids else None
    cache.put("pubchem-cid", f"{kind}:{value}", cid or 0)
    return cid


def _quote(value: str) -> str:
    from urllib.parse import quote
    return quote(value, safe="")


def properties(cid: int) -> list[PropertyRecord]:
    """Computed descriptors. These are PubChem's own calculated values."""
    cid_text = security.validate_cid(cid)
    cached = cache.get("pubchem-props", cid_text)
    if cached is None:
        cached = {}
        for property_list in (_PROPS_CURRENT, _PROPS_LEGACY):
            result = security.get_json(
                f"{BASE}/compound/cid/{cid_text}/property/{property_list}/JSON")
            if result.ok and isinstance(result.data, dict):
                rows = result.data.get("PropertyTable", {}).get("Properties", [])
                candidate = rows[0] if rows else {}
                if isinstance(candidate, dict) and candidate:
                    cached = candidate
                    # Accept this response only if it carried a structure;
                    # otherwise try the other spelling before giving up.
                    if any(candidate.get(key) for key in _SMILES_KEYS):
                        break
        if cached:
            cache.put("pubchem-props", cid_text, cached)
    if not isinstance(cached, dict):
        return []

    mapping = [
        ("molecular_weight", "MolecularWeight", "g/mol"),
        ("logp", "XLogP", ""),
        ("tpsa", "TPSA", "A^2"),
        ("hbd", "HBondDonorCount", ""),
        ("hba", "HBondAcceptorCount", ""),
        ("rotatable_bonds", "RotatableBondCount", ""),
        ("formal_charge", "Charge", ""),
    ]
    records: list[PropertyRecord] = []
    for name, key, unit in mapping:
        number = _safe_float(cached.get(key))
        if number is not None:
            records.append(PropertyRecord(name, number, unit, "PubChem", "curated"))
    for name, key in (("inchikey", "InChIKey"), ("formula", "MolecularFormula")):
        text = cached.get(key)
        if isinstance(text, str) and text:
            records.append(PropertyRecord(name, text, "", "PubChem", "curated"))

    for key in _SMILES_KEYS:
        text = cached.get(key)
        if isinstance(text, str) and text.strip():
            records.append(PropertyRecord("smiles", text.strip(), "",
                                          f"PubChem ({key})", "curated"))
            break
    return records


def smiles_only(cid: int) -> str:
    """Last-resort structure fetch when the property block carried none."""
    cid_text = security.validate_cid(cid)
    cached = cache.get("pubchem-smiles", cid_text)
    if isinstance(cached, str) and cached:
        return cached
    for key in ("SMILES", "ConnectivitySMILES", "CanonicalSMILES"):
        result = security.get_text(
            f"{BASE}/compound/cid/{cid_text}/property/{key}/TXT")
        if result.ok and isinstance(result.data, str):
            text = result.data.strip().splitlines()[0].strip() if result.data.strip() else ""
            if text and not text.lower().startswith("status"):
                cache.put("pubchem-smiles", cid_text, text)
                return text
    return ""


_MELT_RE = re.compile(r"(-?\d{1,3}(?:\.\d+)?)\s*°?\s*C", re.I)

# PubChem reports aqueous solubility in several units, and mg/L is the most
# common of them. Matching only mg/mL silently drops the measured value for
# a large share of compounds and falls through to a prediction, which is how
# a sparingly soluble drug can come back looking freely soluble.
_SOL_RE = re.compile(
    r"(\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)\s*"
    r"(mg/m[lL]|g/[lL]|mg/[lL]|ug/m[lL]|µg/m[lL]|ug/[lL]|µg/[lL]|g/100\s*m[lL])"
)

# Multiplier to convert each unit to mg/mL.
_SOL_UNITS = {
    "mg/ml": 1.0, "mg/mL": 1.0,
    "g/l": 1.0, "g/L": 1.0,
    "mg/l": 1e-3, "mg/L": 1e-3,
    "ug/ml": 1e-3, "µg/ml": 1e-3, "ug/mL": 1e-3, "µg/mL": 1e-3,
    "ug/l": 1e-6, "µg/l": 1e-6, "ug/L": 1e-6, "µg/L": 1e-6,
    "g/100 ml": 10.0, "g/100ml": 10.0,
}


def _parse_solubility(text: str) -> float | None:
    """Return mg/mL from a free-text solubility statement, or None."""
    match = _SOL_RE.search(text)
    if not match:
        return None
    number = _safe_float(match.group(1))
    if number is None or number <= 0:
        return None
    unit = re.sub(r"\s+", " ", match.group(2)).strip().lower()
    factor = _SOL_UNITS.get(unit)
    if factor is None:
        return None
    value = number * factor
    # Anything outside this window is a misparse rather than a solubility.
    return value if 1e-7 < value < 5000 else None


def experimental(cid: int) -> list[PropertyRecord]:
    """Melting point, solubility and pKa from PUG-View experimental sections.

    PUG-View text is free-form, so values are parsed conservatively and
    anything ambiguous is dropped rather than guessed.
    """
    cid_text = security.validate_cid(cid)
    cached = cache.get("pubchem-view", cid_text)
    if cached is None:
        result = security.get_json(f"{VIEW}/{cid_text}/JSON")
        if not result.ok or not isinstance(result.data, dict):
            return []
        cached = _collect_sections(result.data)
        cache.put("pubchem-view", cid_text, cached)
    if not isinstance(cached, dict):
        return []

    records: list[PropertyRecord] = []

    for text in cached.get("Melting Point", [])[:6]:
        match = _MELT_RE.search(text)
        if match:
            value = _safe_float(match.group(1))
            if value is not None and -100.0 <= value <= 600.0:
                records.append(PropertyRecord(
                    "melting_point", value, "C", "PubChem experimental", "experimental"))
                break

    for text in cached.get("Solubility", [])[:10]:
        lowered = text.lower()
        if "water" not in lowered and "aqueous" not in lowered:
            continue
        # Skip statements about organic solvents that also mention water.
        if any(word in lowered for word in
               ("ethanol", "methanol", "dmso", "acetone", "chloroform")):
            continue
        value = _parse_solubility(text)
        if value is not None:
            records.append(PropertyRecord(
                "solubility", value, "mg/mL", "PubChem experimental",
                "experimental", note=text[:160]))
            break

    for text in cached.get("Dissociation Constants", [])[:6]:
        match = re.search(r"pK[aA]\s*[=:]?\s*(\d{1,2}(?:\.\d+)?)", text)
        if match:
            value = _safe_float(match.group(1))
            if value is not None and 0 <= value <= 16:
                records.append(PropertyRecord(
                    "pka", value, "", "PubChem experimental", "experimental",
                    note=text[:160]))
                break

    return records


_WANTED = {"Melting Point", "Solubility", "Dissociation Constants", "LogP"}


def _collect_sections(document: Any, depth: int = 0) -> dict[str, list[str]]:
    """Walk PUG-View and pull the strings under the sections we care about.

    Depth-limited so a malformed or hostile document cannot cause unbounded
    recursion.
    """
    found: dict[str, list[str]] = {}
    if depth > 12 or not isinstance(document, dict):
        return found

    def walk(node: Any, level: int) -> None:
        if level > 12 or not isinstance(node, dict):
            return
        heading = node.get("TOCHeading")
        if heading in _WANTED:
            strings = found.setdefault(heading, [])
            for info in node.get("Information", [])[:12]:
                for item in info.get("Value", {}).get("StringWithMarkup", [])[:4]:
                    text = item.get("String")
                    if isinstance(text, str) and len(strings) < 12:
                        strings.append(text[:300])
        for child in node.get("Section", [])[:60]:
            walk(child, level + 1)

    walk(document.get("Record", {}), 0)
    return found
