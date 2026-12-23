"""Ranked strategies, with the rejected ones and their reasons."""
from __future__ import annotations

import pandas as pd
import streamlit as st

from core import (auth, classify, excipients, references, security,
                  session, strategy)

st.set_page_config(page_title="Formulate · BCSForm", page_icon="⚗️", layout="wide")

auth.require_login()
auth.render_sidebar()
st.title("Formulate")

def render_paper(paper) -> None:
    """One linked reference. All links resolve; none is composed."""
    with st.container(border=True):
        st.markdown(f"**{paper.title}**")
        meta = " · ".join(part for part in (
            paper.first_author + " et al." if paper.first_author else "",
            paper.journal, paper.year,
            f"{paper.citations} citations" if paper.citations else "",
        ) if part)
        if meta:
            st.caption(meta)
        links = []
        if paper.doi:
            links.append(f"[DOI: {paper.doi}](https://doi.org/{paper.doi})")
        if paper.pubmed_url:
            links.append(f"[PubMed]({paper.pubmed_url})")
        if paper.fulltext_url:
            links.append(f"[Free full text]({paper.fulltext_url})")
        if links:
            st.markdown(" · ".join(links))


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

with st.spinner("Working…"):
    properties = session.load_properties(identity)
    result = classify.classify(properties, dose_mg=dose)
    accepted, rejected = strategy.recommend(result, properties, dose)

st.caption(f"{identity.query} · BCS {result.bcs} · DCS {result.dcs} · "
           f"limiting step: {result.limiting_factor}")

if not accepted:
    st.warning("No strategy in the rule base matched. This usually means the "
               "classification is incomplete — check the Classify page.")

for index, item in enumerate(accepted):
    with st.expander(f"{index + 1}. {item.name}  ·  score {item.score:g}",
                     expanded=(index == 0)):
        st.write(item.mechanism)
        grid = st.columns(4)
        grid[0].metric("Expected gain", item.enhancement or "—")
        grid[1].metric("Scale-up risk", item.scale_up_risk or "—")
        grid[2].metric("Cost", item.cost or "—")
        grid[3].metric("Precedent", item.precedent or "—")
        if item.equipment:
            st.write(f"**Equipment:** {item.equipment}")
        if item.watch:
            st.warning(f"Watch: {item.watch}")
        if item.reasons:
            st.caption("Matched because: " + "; ".join(item.reasons))

        st.markdown("**Supporting literature**")
        if st.session_state.get(f"refs_{item.id}") is None:
            if st.button("Find papers for this approach",
                         key=f"btn_{item.id}"):
                with st.spinner("Searching Europe PMC and checking Crossref…"):
                    found = references.for_strategy(item.id, identity.query)
                st.session_state[f"refs_{item.id}"] = found
                st.rerun()
            st.caption("Retrieved live, retraction-checked, never generated.")
        else:
            reference_set = st.session_state[f"refs_{item.id}"]
            if not reference_set:
                st.caption("No papers found that resolve to a DOI or PMID.")
            else:
                st.caption(f"Query: {reference_set.query_note}")
                for paper in reference_set.papers:
                    render_paper(paper)

if rejected:
    st.subheader("Considered and rejected")
    st.caption("A reasoned rejection saves you re-proposing it later.")
    for item in rejected:
        st.markdown(f"**{item.name}** — {item.reason}")

smiles = identity.parent_smiles or identity.smiles
if smiles:
    flags = excipients.check_compatibility(smiles)
    if flags:
        st.subheader("Excipient compatibility flags")
        st.caption("Based on functional groups present in the structure. Each "
                   "names the test that would confirm it before you act.")
        for flag in flags:
            severity = {"high": "🔴", "medium": "🟠", "low": "🟡"}.get(
                flag["severity"], "•")
            with st.expander(f"{severity} {flag['group']} — "
                             f"{', '.join(flag['excipients'][:3])}"):
                st.write(flag["effect"])
                st.write(f"**Confirm with:** {flag['confirm']}")
                st.write(f"**If confirmed:** {flag['fix']}")

pka_acidic = properties.value("pka_acidic")
pka_basic = properties.value("pka_basic")
if pka_acidic is not None or pka_basic is not None:
    verdict = excipients.salt_or_cocrystal(pka_acidic, pka_basic)
    if verdict["reason"]:
        st.subheader("Salt or cocrystal")
        st.write(f"**{verdict['verdict'].title()}** — {verdict['reason']}")


# --- merged bibliography ---------------------------------------------------
gathered = [value for key, value in st.session_state.items()
            if key.startswith("refs_") and value]
if gathered:
    st.divider()
    st.subheader("References")
    st.caption(
        "Every entry resolves to a DOI or PMID and was checked against "
        "Crossref for retraction. Carrier choices in the literature are "
        "reported for one drug at one drug load — check both before "
        "transferring a ratio to your molecule."
    )

    numbered = references.numbered_bibliography(gathered)
    for number, paper in numbered:
        line = references.vancouver(paper, number)
        if paper.doi:
            st.markdown(f"{line[:-len('doi:' + paper.doi)]}"
                        f"[doi:{paper.doi}](https://doi.org/{paper.doi})")
        else:
            st.markdown(line)

    style = st.radio("Export format", ["vancouver", "apa", "bibtex", "ris"],
                     horizontal=True)
    payload = references.export(gathered, style)
    extension = {"bibtex": "bib", "ris": "ris"}.get(style, "txt")
    st.download_button(
        f"Download {len(numbered)} references",
        data=payload,
        file_name=f"bcsform_references.{extension}",
        mime="text/plain",
    )
    with st.expander("Preview the export"):
        st.code(payload, language="text")

    if st.button("Clear references"):
        for key in [k for k in st.session_state if k.startswith("refs_")]:
            del st.session_state[key]
        st.rerun()
