"""Build a formatted, linked reference list for a study.

Every entry traces to a DOI or PMID that resolves. Nothing is composed
from memory: the metadata comes from Europe PMC and the retraction status
from Crossref, and a paper that fails either check is not listed.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

from core import evidence

# Each strategy maps to the search terms that find evidence for it. The
# second element is the carrier or agent class; the third the technique.
STRATEGY_TERMS: dict[str, tuple[str, str]] = {
    "immediate_release": ("immediate release", "tablet formulation"),
    "particle_size_reduction": ("micronization", "dissolution rate enhancement"),
    "nanomilling": ("nanosuspension", "wet media milling"),
    "amorphous_solid_dispersion": ("HPMCAS", "amorphous solid dispersion"),
    "lipid_system": ("SNEDDS", "self emulsifying drug delivery"),
    "cyclodextrin": ("cyclodextrin", "inclusion complex"),
    "salt_formation": ("salt", "salt selection solubility"),
    "cocrystal": ("coformer", "pharmaceutical cocrystal"),
    "permeation_enhancer": ("permeation enhancer", "intestinal absorption"),
    "mucoadhesive": ("mucoadhesive polymer", "residence time absorption"),
    "prodrug": ("prodrug", "bioavailability enhancement"),
    "route_change": ("intranasal", "alternative route bioavailability"),
}


@dataclass
class ReferenceSet:
    """References gathered for one recommendation."""
    subject: str
    papers: list[evidence.Paper] = field(default_factory=list)
    query_note: str = ""

    def __bool__(self) -> bool:
        return bool(self.papers)


def _clean(text: str) -> str:
    """Collapse whitespace and strip trailing punctuation from a title."""
    collapsed = re.sub(r"\s+", " ", str(text)).strip()
    return collapsed.rstrip(". ")


def vancouver(paper: evidence.Paper, number: int | None = None) -> str:
    """Vancouver style, the convention in pharmaceutical journals."""
    parts = []
    if number is not None:
        parts.append(f"{number}.")
    if paper.authors:
        authors = _clean(paper.authors)
        parts.append(authors if authors.endswith(".") else authors + ".")
    title = _clean(paper.title)
    if title:
        parts.append(title + ".")
    if paper.journal:
        parts.append(_clean(paper.journal) + ".")
    if paper.year:
        parts.append(paper.year + ".")
    if paper.doi:
        parts.append(f"doi:{paper.doi}")
    elif paper.pmid:
        parts.append(f"PMID:{paper.pmid}")
    return " ".join(parts)


def apa(paper: evidence.Paper) -> str:
    author = paper.first_author or "Anonymous"
    year = paper.year or "n.d."
    title = _clean(paper.title)
    journal = _clean(paper.journal)
    tail = f" https://doi.org/{paper.doi}" if paper.doi else ""
    return f"{author} et al. ({year}). {title}. {journal}.{tail}"


def bibtex(paper: evidence.Paper, key: str) -> str:
    safe_key = re.sub(r"[^A-Za-z0-9_]", "", key) or "ref"
    lines = [f"@article{{{safe_key},"]
    if paper.authors:
        lines.append(f"  author = {{{_clean(paper.authors)}}},")
    lines.append(f"  title = {{{_clean(paper.title)}}},")
    if paper.journal:
        lines.append(f"  journal = {{{_clean(paper.journal)}}},")
    if paper.year:
        lines.append(f"  year = {{{paper.year}}},")
    if paper.doi:
        lines.append(f"  doi = {{{paper.doi}}},")
    if paper.pmid:
        lines.append(f"  pmid = {{{paper.pmid}}},")
    lines.append("}")
    return "\n".join(lines)


def ris(paper: evidence.Paper) -> str:
    lines = ["TY  - JOUR"]
    for author in [a.strip() for a in paper.authors.split(",") if a.strip()][:12]:
        lines.append(f"AU  - {author}")
    lines.append(f"TI  - {_clean(paper.title)}")
    if paper.journal:
        lines.append(f"JO  - {_clean(paper.journal)}")
    if paper.year:
        lines.append(f"PY  - {paper.year}")
    if paper.doi:
        lines.append(f"DO  - {paper.doi}")
    if paper.pmid:
        lines.append(f"AN  - {paper.pmid}")
    lines.append("ER  - ")
    return "\n".join(lines)


def for_strategy(strategy_id: str, drug: str | None, want: int = 3
                 ) -> ReferenceSet:
    """Find evidence for one recommended strategy."""
    terms = STRATEGY_TERMS.get(strategy_id)
    if terms is None:
        return ReferenceSet(subject=strategy_id)
    carrier, technique = terms
    papers = evidence.two_tier(drug, carrier, technique, want=want)
    note = f"{drug + ' + ' if drug else ''}{carrier} + {technique}"
    return ReferenceSet(subject=strategy_id, papers=papers, query_note=note)


def for_excipient(excipient: str, technique: str, drug: str | None = None,
                  want: int = 3) -> ReferenceSet:
    """Find evidence for one excipient used with one technique."""
    papers = evidence.two_tier(drug, excipient, technique, want=want)
    return ReferenceSet(subject=f"{excipient} / {technique}", papers=papers,
                        query_note=f"{excipient} + {technique}")


def numbered_bibliography(sets: list[ReferenceSet]) -> list[tuple[int, evidence.Paper]]:
    """Merge several reference sets into one numbered list, deduplicated."""
    seen: set[str] = set()
    numbered: list[tuple[int, evidence.Paper]] = []
    for reference_set in sets:
        for paper in reference_set.papers:
            key = paper.doi or paper.pmid
            if not key or key in seen:
                continue
            seen.add(key)
            numbered.append((len(numbered) + 1, paper))
    return numbered


def export(sets: list[ReferenceSet], style: str = "vancouver") -> str:
    """Render the merged bibliography in the requested format."""
    numbered = numbered_bibliography(sets)
    if not numbered:
        return ""
    if style == "bibtex":
        return "\n\n".join(
            bibtex(paper, f"{paper.first_author.split()[0] if paper.first_author else 'ref'}{paper.year}{number}")
            for number, paper in numbered)
    if style == "ris":
        return "\n\n".join(ris(paper) for _, paper in numbered)
    if style == "apa":
        return "\n".join(apa(paper) for _, paper in numbered)
    return "\n".join(vancouver(paper, number) for number, paper in numbered)
