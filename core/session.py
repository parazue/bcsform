"""Shared helpers for the Streamlit pages.

All rendering goes through here so that no page writes user-controlled
text into markup. Streamlit escapes by default; unsafe_allow_html is never
used anywhere in this application.
"""
from __future__ import annotations

import streamlit as st

from core import classify, resolver, security
from core.fetchers import chembl, pubchem
from core.predictors import descriptors, solubility as solubility_predictor
from core.properties import PropertySet

CONFIDENCE_LABEL = {
    "high": "measured",
    "medium": "curated",
    "low": "predicted",
}


@st.cache_data(ttl=3600, show_spinner=False, max_entries=200)
def _cached_identity(term: str, kind: str) -> dict:
    identity = resolver.resolve(term, kind or None)
    return {
        "cid": identity.cid, "query": identity.query, "kind": identity.kind,
        "smiles": identity.smiles, "inchikey": identity.inchikey,
        "formula": identity.formula, "is_salt": identity.is_salt,
        "counterion": identity.counterion, "parent_smiles": identity.parent_smiles,
        "note": identity.note,
    }


def resolve_cached(term: str, kind: str = "") -> resolver.Identity:
    data = _cached_identity(term, kind)
    return resolver.Identity(**data)


@st.cache_data(ttl=3600, show_spinner=False, max_entries=200)
def _cached_properties(cid: int | None, smiles: str, inchikey: str) -> list[dict]:
    collected = PropertySet()
    if cid:
        collected.extend(pubchem.properties(cid))
        collected.extend(pubchem.experimental(cid))
    if inchikey:
        collected.extend(chembl.properties(inchikey))
    target = smiles or ""
    if target:
        collected.extend(descriptors.compute(target))
        record = descriptors.hildebrand(target)
        if record is not None:
            collected.add(record)
        if "solubility" not in collected:
            predicted = solubility_predictor.predict(
                target, collected.value("molecular_weight"), collected.value("logp"))
            if predicted is not None:
                collected.add(predicted)
    return [r.as_dict() for r in
            [collected.get(n) for n in collected.names()] if r]


def load_properties(identity: resolver.Identity) -> PropertySet:
    from core.properties import PropertyRecord
    rows = _cached_properties(identity.cid, identity.parent_smiles or identity.smiles,
                              identity.inchikey)
    collected = PropertySet()
    for row in rows:
        collected.add(PropertyRecord(
            name=row["name"], value=row["value"], unit=row.get("unit", ""),
            source=row.get("source", ""), method=row.get("method", "predicted"),
            note=row.get("note", ""), retrieved=row.get("retrieved", ""),
        ))
    for name, value in st.session_state.get("overrides", {}).items():
        collected.override(name, value)
    return collected


def sidebar_input() -> tuple[str, str, float]:
    """Shared identifier and dose entry. Returns term, kind and dose."""
    with st.sidebar:
        st.subheader("Compound")
        term = st.text_input(
            "Name, CAS, SMILES or InChIKey",
            value=st.session_state.get("term", "itraconazole"),
            max_chars=security.MAX_SMILES_LEN,
            help="Try itraconazole, carbamazepine, furosemide or metformin.",
        )
        kind = st.selectbox(
            "Identifier type",
            ["auto", "name", "cas", "smiles", "inchikey"],
            index=0,
        )
        dose = st.number_input(
            "Highest strength (mg)",
            min_value=0.01, max_value=10000.0,
            value=float(st.session_state.get("dose", 200.0)),
            step=5.0,
            help="The highest single strength, which is what BCS uses.",
        )
        st.session_state["term"] = term
        st.session_state["dose"] = dose
    return term, ("" if kind == "auto" else kind), float(dose)


def provenance_badge(method: str) -> str:
    return {
        "user": "your value",
        "experimental": "measured",
        "curated": "curated",
        "estimated": "estimated",
        "predicted": "predicted",
    }.get(method, method)


def show_error(message: str) -> None:
    st.error(message)


def diagnostics(identity, properties) -> dict:
    """What resolved and what did not, for the diagnostics panel.

    A silent gap is worse than a visible one: when a structure fails to
    resolve, every RDKit-derived field disappears and the classification
    reads simply "unknown", which looks like the molecule's fault rather
    than the pipeline's.
    """
    from core.predictors.descriptors import RDKIT

    smiles = identity.parent_smiles or identity.smiles
    solubility_record = properties.get("solubility")
    return {
        "PubChem CID resolved": bool(identity.cid),
        "Structure (SMILES) resolved": bool(smiles),
        "RDKit available": bool(RDKIT),
        "Descriptors computed": "tpsa" in properties,
        "Solubility available": solubility_record is not None,
        "Solubility basis": (solubility_record.method
                             if solubility_record else "none"),
        "Properties collected": len(properties),
    }


def explain_missing(identity, properties) -> str:
    """One sentence naming the first broken link, or an empty string."""
    from core.predictors.descriptors import RDKIT

    smiles = identity.parent_smiles or identity.smiles
    if not smiles:
        return ("No chemical structure could be retrieved for this compound, "
                "so nothing that depends on the structure could be computed "
                "\u2014 including the predicted solubility that the "
                "classification needs. Paste a SMILES and set the identifier "
                "type to `smiles` to continue.")
    if not RDKIT:
        return ("RDKit is not available in this deployment, so descriptors "
                "and predicted solubility could not be computed. Check that "
                "`rdkit` installed correctly in the deployment log.")
    if "solubility" not in properties:
        return ("No measured solubility was published and the prediction "
                "could not be computed from this structure.")
    return ""


def guard(term: str) -> bool:
    """Validate the identifier before any network call."""
    try:
        security.clean_text(term, "Identifier")
    except security.ValidationError as exc:
        st.warning(str(exc))
        return False
    return True
