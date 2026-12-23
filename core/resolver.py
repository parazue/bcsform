"""Resolve any identifier to one compound, and flag salt forms.

A salt and its free base are different substances with different
solubility, so the resolver reports which it matched rather than letting
the difference pass silently into the classification.
"""
from __future__ import annotations

import re
from dataclasses import dataclass

from core import security
from core.fetchers import pubchem

# Counterions seen in pharmaceutical salts, as SMILES fragments.
_COUNTERIONS = {
    "Cl": "hydrochloride", "[Cl-]": "hydrochloride",
    "[Na+]": "sodium", "[K+]": "potassium", "[Ca+2]": "calcium",
    "[Mg+2]": "magnesium", "Br": "hydrobromide", "[Br-]": "hydrobromide",
    "OS(=O)(=O)O": "sulfate", "[O-]S(=O)(=O)[O-]": "sulfate",
    "CS(=O)(=O)O": "mesylate", "OC(=O)C(=O)O": "oxalate",
    "OC(=O)CC(O)(CC(=O)O)C(=O)O": "citrate",
    "OC(=O)\\C=C\\C(=O)O": "fumarate", "OC(=O)/C=C\\C(=O)O": "maleate",
    "CC(=O)O": "acetate", "OC(=O)C(O)C(O)C(=O)O": "tartrate",
    "[N+](=O)[O-]": "nitrate", "OP(=O)(O)O": "phosphate",
}

_IDENTIFIER_HINTS = (
    ("inchikey", re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")),
    ("cas", re.compile(r"^\d{2,7}-\d{2}-\d$")),
)


@dataclass(frozen=True)
class Identity:
    cid: int | None
    query: str
    kind: str
    smiles: str = ""
    inchikey: str = ""
    formula: str = ""
    is_salt: bool = False
    counterion: str = ""
    parent_smiles: str = ""
    note: str = ""


def detect_kind(term: str) -> str:
    """Guess what the user typed. Name is the fallback."""
    text = term.strip()
    upper = text.upper()
    for kind, pattern in _IDENTIFIER_HINTS:
        if pattern.match(upper):
            return kind
    # A SMILES almost always carries a character a drug name never does.
    if any(ch in text for ch in "=#[]()@\\") and " " not in text:
        return "smiles"
    return "name"


def split_salt(smiles: str) -> tuple[str, str]:
    """Return the largest fragment and the name of the counterion, if any."""
    if "." not in smiles:
        return smiles, ""
    fragments = [f for f in smiles.split(".") if f]
    if not fragments:
        return smiles, ""
    longest = max(range(len(fragments)), key=lambda i: len(fragments[i]))
    parent = fragments[longest]
    others = [f for i, f in enumerate(fragments) if i != longest]
    for fragment in others:
        label = _COUNTERIONS.get(fragment)
        if label:
            return parent, label
    return parent, (others[0][:24] if others else "")


def resolve(term: str, kind: str | None = None) -> Identity:
    """Resolve a user identifier. Raises ValidationError on bad input."""
    text = security.clean_text(term, "Identifier")
    resolved_kind = kind or detect_kind(text)

    cid = pubchem.resolve_cid(text, resolved_kind)
    if cid is None:
        return Identity(None, text, resolved_kind,
                        note="Not found in PubChem. Enter a SMILES to continue.")

    records = {r.name: r.value for r in pubchem.properties(cid)}
    smiles = str(records.get("smiles", "") or "")
    if not smiles:
        smiles = pubchem.smiles_only(cid)
    parent, counterion = split_salt(smiles)
    return Identity(
        cid=cid,
        query=text,
        kind=resolved_kind,
        smiles=smiles,
        inchikey=str(records.get("inchikey", "")),
        formula=str(records.get("formula", "")),
        is_salt=bool(counterion) or "." in smiles,
        counterion=counterion,
        parent_smiles=parent,
    )
