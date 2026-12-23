"""BCSForm — formulation development support for any drug substance."""
from __future__ import annotations

import streamlit as st

from core import auth

st.set_page_config(
    page_title="BCSForm",
    page_icon="⚗️",
    layout="wide",
    initial_sidebar_state="expanded",
)

auth.require_login()
auth.render_sidebar()

st.title("BCSForm")
st.caption(
    "Open-access formulation development support. Classify any drug substance, "
    "see which enabling technologies fit it, and read the evidence behind each "
    "recommendation."
)

st.markdown(
    """
### What this does

Enter a drug by name, CAS number, SMILES or InChIKey. BCSForm fetches what is
publicly known about it, predicts what is not, and works through to a
formulation route — showing its workings and naming the weakest number it
relied on at every step.

**Start with `Classify` in the sidebar.**
"""
)

left, right = st.columns(2)

with left:
    st.subheader("What it covers")
    st.markdown(
        """
- **Classify** — BCS, DCS and developability filters with full provenance
- **Formulate** — ranked strategies, and the ones rejected with reasons
- **Excipients** — polymer, solvent and compatibility screening
- **Evidence** — retrieved papers, retraction-checked
- **Calculators** — D0, f2, release kinetics, powder properties
- **Troubleshoot** — symptom to cause to confirmatory test
"""
    )

with right:
    st.subheader("What it does not do")
    st.markdown(
        """
- It reasons about **molecules**; formulation happens with **solids**.
  Polymorph, hydrate state and crystallinity are not inferable from a
  structure and change the answer.
- Predicted solubility carries about **one log unit** of error, enough to
  move a borderline compound between Class I and Class II.
- It supports a decision. It does not make one. Every output needs
  experimental confirmation.
"""
    )

st.divider()
st.caption(
    "Data from PubChem, ChEMBL, openFDA, DailyMed and Europe PMC. "
    "Predictions from RDKit and published models. "
    "Code MIT licensed; curated tables CC-BY-4.0."
)
