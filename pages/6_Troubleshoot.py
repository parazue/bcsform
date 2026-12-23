"""Reverse mode: symptom to cause to confirmatory test."""
from __future__ import annotations

import os

import streamlit as st

from core import auth
import yaml

st.set_page_config(page_title="Troubleshoot · BCSForm", page_icon="⚗️", layout="wide")

auth.require_login()
auth.render_sidebar()
st.title("Troubleshoot")

st.caption(
    "Start from the problem you are actually facing. The confirmatory test is "
    "listed before the fixes on purpose — establish which cause is responsible "
    "before changing anything."
)

PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                    "data", "troubleshooting.yaml")


@st.cache_data(ttl=3600)
def load_problems() -> list[dict]:
    with open(PATH, "r", encoding="utf-8") as handle:
        document = yaml.safe_load(handle)
    if not isinstance(document, dict):
        return []
    return [p for p in document.get("problems", []) if isinstance(p, dict)]


problems = load_problems()
if not problems:
    st.error("The troubleshooting data file could not be read.")
    st.stop()

stages = sorted({str(p.get("stage", "Other")) for p in problems})
chosen_stages = st.multiselect("Filter by stage", stages, default=stages)

visible = [p for p in problems if str(p.get("stage", "Other")) in chosen_stages]
st.caption(f"{len(visible)} of {len(problems)} entries")

for problem in visible:
    with st.expander(f"{problem.get('symptom', '')}  ·  {problem.get('stage', '')}"):
        st.write("**Likely causes, most common first**")
        for cause in problem.get("causes", []):
            st.markdown(f"- {cause}")
        confirm = str(problem.get("confirm", "")).strip()
        if confirm:
            st.info(f"**Confirm first:** {confirm}")
        st.write("**Then, depending on what the test shows**")
        for fix in problem.get("fixes", []):
            st.markdown(f"- {fix}")
