"""Retrieved literature for a drug, excipient and technique."""
from __future__ import annotations

import streamlit as st

from core import auth, evidence, references, security

st.set_page_config(page_title="Evidence · BCSForm", page_icon="⚗️", layout="wide")

auth.require_login()
auth.render_sidebar()
st.title("Evidence")

st.caption(
    "Papers are retrieved from Europe PMC and checked against Crossref for "
    "retraction before they are shown. Nothing here is generated."
)

cols = st.columns(3)
drug = cols[0].text_input("Drug (optional)", value="itraconazole", max_chars=80)
excipient = cols[1].text_input("Excipient or carrier", value="HPMCAS", max_chars=80)
technique = cols[2].text_input("Technique", value="solid dispersion", max_chars=80)

include_generic = st.checkbox(
    "Also search the technique without the drug name", value=True,
    help="A new chemical entity has no literature of its own, but the "
         "technique and the carrier do.",
)

if st.button("Search", type="primary"):
    if not excipient.strip() and not technique.strip():
        st.warning("Enter at least an excipient or a technique.")
        st.stop()
    try:
        for value in (drug, excipient, technique):
            if value.strip():
                security.clean_text(value, "Search term", 80)
    except security.ValidationError as exc:
        st.warning(str(exc))
        st.stop()

    with st.spinner("Searching Europe PMC and checking Crossref…"):
        if include_generic:
            papers = evidence.two_tier(drug or None, excipient, technique)
        else:
            papers = [p for p in evidence.search(drug or None, excipient, technique)[:5]
                      if not evidence.is_retracted(p.doi)]

    if not papers:
        st.info("No papers found that resolve to a DOI or PMID. Try broader terms.")
    else:
        st.success(f"{len(papers)} papers, retraction-checked.")
        st.session_state["evidence_results"] = papers
        for index, paper in enumerate(papers, start=1):
            with st.container(border=True):
                st.markdown(f"**{index}. {paper.title}**")
                meta = " · ".join(part for part in (
                    paper.first_author + " et al." if paper.first_author else "",
                    paper.journal, paper.year,
                    f"{paper.citations} citations" if paper.citations else "",
                    "open access" if paper.is_open_access else "",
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

    st.caption(
        "Carrier choices in the literature are reported for one drug at one "
        "drug load. Check the load and the stability duration in each paper "
        "before transferring a ratio to your molecule."
    )


results = st.session_state.get("evidence_results")
if results:
    st.divider()
    st.subheader("Export")
    reference_set = references.ReferenceSet(subject="search", papers=results)
    style = st.radio("Format", ["vancouver", "apa", "bibtex", "ris"],
                     horizontal=True, key="evidence_style")
    payload = references.export([reference_set], style)
    extension = {"bibtex": "bib", "ris": "ris"}.get(style, "txt")
    st.download_button("Download references", data=payload,
                       file_name=f"bcsform_references.{extension}",
                       mime="text/plain")
    with st.expander("Preview"):
        st.code(payload, language="text")
