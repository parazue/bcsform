"""Classification with full provenance."""
from __future__ import annotations

import pandas as pd
import streamlit as st

from core import auth, classify, security, session

st.set_page_config(page_title="Classify · BCSForm", page_icon="⚗️", layout="wide")

auth.require_login()
auth.render_sidebar()
st.title("Classify")

term, kind, dose = session.sidebar_input()

with st.sidebar:
    st.subheader("Optional inputs")
    metabolism = st.selectbox(
        "Extent of metabolism (for BDDCS)",
        ["not known", "extensive", "poor"],
        help="BDDCS turns on this. Without it the BDDCS class stays unknown "
             "rather than being guessed.",
    )
    papp = st.number_input(
        "Measured Caco-2 Papp (1e-6 cm/s), 0 if none",
        min_value=0.0, max_value=1000.0, value=0.0, step=0.5,
    )

if not session.guard(term):
    st.stop()

try:
    identity = session.resolve_cached(term, kind)
except security.ValidationError as exc:
    st.warning(str(exc))
    st.stop()

if identity.cid is None:
    st.error(identity.note or "Compound not found.")
    st.info("If this is a new chemical entity, paste its SMILES and set the "
            "identifier type to `smiles`.")
    st.stop()

head = st.columns(4)
head[0].metric("PubChem CID", identity.cid)
head[1].metric("Formula", identity.formula or "—")
head[2].metric("Salt form", identity.counterion or ("mixture" if identity.is_salt else "free form"))
head[3].metric("Dose", f"{dose:g} mg")

if identity.is_salt:
    st.warning(
        f"This resolved to a salt ({identity.counterion or 'unidentified counterion'}). "
        "Solubility and Dose Number below are computed on the species as resolved. "
        "If your dose refers to the free base, enter the base's SMILES instead — "
        "the two can differ by two orders of magnitude in solubility."
    )

with st.spinner("Fetching properties…"):
    properties = session.load_properties(identity)

if len(properties) == 0:
    st.error("No properties could be retrieved or computed for this structure.")
    st.stop()

missing = session.explain_missing(identity, properties)
if missing:
    st.error(missing)

result = classify.classify(
    properties, dose_mg=dose,
    measured_papp=(papp if papp > 0 else None),
    metabolism=(None if metabolism == "not known" else metabolism),
)

st.subheader("Result")
cols = st.columns(4)
cols[0].metric("BCS", result.bcs)
cols[1].metric("DCS", result.dcs)
cols[2].metric("BDDCS", result.bddcs)
cols[3].metric("Dose Number",
               "—" if result.dose_number is None else f"{result.dose_number:.3g}")

st.write(f"**Rate-limiting step:** {result.limiting_factor}")
if result.failure_mode:
    st.write(f"**Failure mode:** {result.failure_mode}")
    if result.failure_mode == "brick dust":
        st.caption("High melting point with modest lipophilicity: the crystal "
                   "lattice is the barrier, so lattice disruption helps and a "
                   "lipid vehicle will not.")
    elif result.failure_mode == "grease ball":
        st.caption("High lipophilicity with a modest melting point: solvation "
                   "is the barrier, so a lipid vehicle helps.")

if result.weakest_input:
    st.info(f"Weakest input behind this call: {result.weakest_input}.")

for caveat in result.caveats:
    st.warning(caveat)

st.subheader("Properties and where each came from")
rows = []
for name in properties.names():
    record = properties.get(name)
    rows.append({
        "Property": name.replace("_", " "),
        "Value": record.display(),
        "Basis": session.provenance_badge(record.method),
        "Source": record.source,
        "Note": record.note[:120],
    })
st.dataframe(pd.DataFrame(rows), width="stretch", hide_index=True)

st.subheader("Override a value")
st.caption("If you have measured a property yourself, enter it here. Your "
           "value outranks everything fetched and the classification recomputes.")
over = st.columns(3)
field = over[0].selectbox("Property", ["solubility", "logp", "melting_point",
                                       "molecular_weight"])
new_value = over[1].number_input("Measured value", value=0.0, step=0.01,
                                 format="%.5f")
if over[2].button("Apply override", width="stretch"):
    if new_value > 0:
        st.session_state.setdefault("overrides", {})[field] = float(new_value)
        st.rerun()
    else:
        st.warning("Enter a value greater than zero.")

if st.session_state.get("overrides"):
    st.caption("Active overrides: " + ", ".join(
        f"{k} = {v:g}" for k, v in st.session_state["overrides"].items()))
    if st.button("Clear overrides"):
        st.session_state["overrides"] = {}
        st.rerun()

flags = result.flags
if flags:
    st.subheader("Developability filters")
    flag_cols = st.columns(3)
    if "lipinski_violations" in flags:
        flag_cols[0].metric("Lipinski violations", flags["lipinski_violations"])
    if "veber_pass" in flags:
        flag_cols[1].metric("Veber", "pass" if flags["veber_pass"] else "fail")
    if "gsk_4_400" in flags:
        flag_cols[2].metric("GSK 4/400", "pass" if flags["gsk_4_400"] else "fail")

with st.expander("Diagnostics"):
    st.caption("What resolved and what did not. Useful when a result reads "
               "`unknown` and you need to know whether that is the molecule "
               "or the pipeline.")
    for label, value in session.diagnostics(identity, properties).items():
        if isinstance(value, bool):
            st.write(f"{'OK' if value else 'MISSING'} — {label}")
        else:
            st.write(f"{label}: {value}")
    if identity.smiles:
        st.code(identity.smiles, language="text")

st.session_state["classification"] = {
    "bcs": result.bcs, "dcs": result.dcs,
    "limiting_factor": result.limiting_factor,
    "failure_mode": result.failure_mode,
}
