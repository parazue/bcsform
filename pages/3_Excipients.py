"""Polymer and solvent screening with the calculation shown."""
from __future__ import annotations

import pandas as pd
import streamlit as st

from core import auth, excipients, security, session

st.set_page_config(page_title="Excipients · BCSForm", page_icon="⚗️", layout="wide")

auth.require_login()
auth.render_sidebar()
st.title("Excipients")

term, kind, dose = session.sidebar_input()
if not session.guard(term):
    st.stop()

try:
    identity = session.resolve_cached(term, kind)
except security.ValidationError as exc:
    st.warning(str(exc))
    st.stop()

if identity.cid is None:
    st.error(identity.note or "Compound not found. Try a SMILES.")
    st.stop()

properties = session.load_properties(identity)
smiles = identity.parent_smiles or identity.smiles
melting = properties.value("melting_point")
hildebrand = properties.value("hildebrand")

st.caption(
    "Polymer and solvent parameters below are literature-typical values for "
    "the named grade, not measurements on your lot. Treat them as a shortlist "
    "to screen, not a selection to adopt."
)

if hildebrand is None:
    st.warning("The drug's solubility parameter could not be estimated, so "
               "polymer screening is unavailable. A valid structure is needed.")
    st.stop()

cols = st.columns(3)
cols[0].metric("Drug solubility parameter", f"{float(hildebrand):.1f} MPa^0.5")
cols[1].metric("Melting point",
               "—" if melting is None else f"{float(melting):.0f} °C")
if melting is not None:
    cols[2].metric("Estimated drug Tg",
                   f"{excipients.estimate_tg_from_melting(float(melting)):.0f} °C")

drug_load = st.slider("Drug load for the Tg calculation (% w/w)", 5, 60, 25, 5)

st.subheader("Polymer screening for an amorphous dispersion")
fits = excipients.screen_polymers(smiles, melting, drug_load=drug_load / 100.0)
if fits:
    frame = pd.DataFrame([{
        "Polymer": f"{f.name} ({f.grade})",
        "Hansen distance": f.distance,
        "Blend Tg (°C)": "—" if f.blend_tg is None else f.blend_tg,
        "Max drug load (%)": f.max_drug_load,
        "Verdict": f.verdict,
        "pH dependent": "yes" if f.ph_dependent else "no",
        "Notes": f.notes,
    } for f in fits])
    st.dataframe(frame, width="stretch", hide_index=True)
    st.caption(
        "Hansen distance below 7 reads as likely miscible, above 10 as "
        "unlikely. A blend Tg under 50 °C will not survive accelerated "
        "stability whatever the miscibility says."
    )
else:
    st.info("No polymer fits could be computed.")

st.subheader("Solvent screening")
solvent_fits = excipients.screen_solvents(smiles)
if solvent_fits:
    frame = pd.DataFrame([{
        "Solvent": f.name,
        "Hansen distance": f.distance,
        "Boiling point (°C)": f.bp_c,
        "ICH class": f.ich_class or "—",
        "Verdict": f.verdict,
        "Process fit": f.process,
    } for f in solvent_fits])
    st.dataframe(frame, width="stretch", hide_index=True)

st.subheader("Lipid system")
logp = properties.value("logp")
hlb = excipients.required_hlb(logp)
if hlb is None:
    st.info("logP is unavailable, so the required HLB cannot be estimated.")
else:
    st.metric("Estimated required HLB", hlb)
    blend = excipients.surfactant_blend(hlb, 15.0, 4.3)
    if blend:
        st.write(
            f"A blend of Tween 80 (HLB 15.0) and Span 80 (HLB 4.3) reaching "
            f"HLB {hlb:g} is roughly **{blend[0] * 100:.0f}% Tween 80** and "
            f"**{blend[1] * 100:.0f}% Span 80** by mass."
        )
    if logp is not None and float(logp) < 2:
        st.warning("Below logP 2 the drug is unlikely to dissolve in the oil "
                   "phase at a useful load, so a lipid system is a poor fit.")
