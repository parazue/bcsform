"""Literature evidence from Europe PMC, with retraction checking.

Citations are retrieved, never generated. Nothing is returned without a
resolvable DOI or PMID, and anything Crossref marks as retracted or
withdrawn is dropped rather than shown with a warning.
"""
from __future__ import annotations

import re
from dataclasses import dataclass

from core import cache, security

EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
CROSSREF = "https://api.crossref.org/works"

MAX_HITS = 25
SHOW_HITS = 5

# Europe PMC query syntax characters we never let through from user input.
_UNSAFE_QUERY = re.compile(r'[":()\[\]{}\\*?~^]')


@dataclass
class Paper:
    title: str
    journal: str
    year: str
    doi: str
    pmid: str
    is_open_access: bool
    citations: int
    score: float
    snippet: str = ""
    authors: str = ""
    pmcid: str = ""

    @property
    def first_author(self) -> str:
        if not self.authors:
            return ""
        return self.authors.split(",")[0].strip().rstrip(".")

    @property
    def pubmed_url(self) -> str:
        return f"https://pubmed.ncbi.nlm.nih.gov/{self.pmid}/" if self.pmid else ""

    @property
    def fulltext_url(self) -> str:
        """A free full-text link where one exists, else empty."""
        if self.pmcid:
            return f"https://europepmc.org/article/PMC/{self.pmcid}"
        if self.is_open_access and self.pmid:
            return f"https://europepmc.org/article/MED/{self.pmid}"
        return ""

    @property
    def url(self) -> str:
        if self.doi:
            return f"https://doi.org/{self.doi}"
        if self.pmid:
            return f"https://europepmc.org/article/MED/{self.pmid}"
        return ""


def _quote_term(term: str) -> str:
    """Make a free-text term safe to drop inside a Europe PMC query.

    Query operators are stripped rather than escaped, because a drug or
    excipient name never legitimately contains them, and a stripped term
    simply searches for fewer things rather than searching for something
    the user did not ask for.
    """
    text = str(term)
    # Drop control characters outright; they have no place in a query and
    # a newline would let a term become a second header line downstream.
    text = "".join(ch for ch in text if ch.isprintable())
    cleaned = _UNSAFE_QUERY.sub(" ", text).strip()
    cleaned = re.sub(r"\s+", " ", cleaned)[:80]
    return f'"{cleaned}"' if cleaned else ""


def build_query(drug: str | None, excipient: str | None,
                technique: str | None) -> str:
    parts = []
    for term in (drug, excipient, technique):
        quoted = _quote_term(term) if term else ""
        if quoted:
            parts.append(quoted)
    if not parts:
        return ""
    return " AND ".join(parts)


def search(drug: str | None, excipient: str | None, technique: str | None,
           limit: int = MAX_HITS) -> list[Paper]:
    """Run one Europe PMC query and return ranked, verified papers."""
    query = build_query(drug, excipient, technique)
    if not query:
        return []

    cached = cache.get("epmc", query)
    if cached is None:
        result = security.get_json(EPMC, params={
            "query": query,
            "format": "json",
            "pageSize": min(int(limit), 50),
            "resultType": "core",
        })
        if not result.ok or not isinstance(result.data, dict):
            return []
        cached = result.data.get("resultList", {}).get("result", [])
        cache.put("epmc", query, cached)
    if not isinstance(cached, list):
        return []

    papers: list[Paper] = []
    for row in cached[:limit]:
        if not isinstance(row, dict):
            continue
        doi = str(row.get("doi", "") or "")
        pmid = str(row.get("pmid", "") or "")
        if not doi and not pmid:
            continue      # nothing resolvable, so it is not shown
        try:
            citations = int(row.get("citedByCount", 0) or 0)
        except (TypeError, ValueError):
            citations = 0
        papers.append(Paper(
            title=str(row.get("title", ""))[:300],
            journal=str(row.get("journalTitle", ""))[:120],
            year=str(row.get("pubYear", ""))[:4],
            doi=doi[:200],
            pmid=pmid[:20],
            is_open_access=str(row.get("isOpenAccess", "N")) == "Y",
            citations=citations,
            score=0.0,
            authors=str(row.get("authorString", ""))[:300],
            pmcid=str(row.get("pmcid", "") or "")[:20],
        ))

    for paper in papers:
        paper.score = _rank(paper, drug, excipient, technique)
    papers.sort(key=lambda p: -p.score)
    return papers


def two_tier(drug: str | None, excipient: str, technique: str,
             want: int = SHOW_HITS) -> list[Paper]:
    """Drug-specific evidence first, then evidence for the method alone.

    The second tier matters because a novel molecule has no literature of
    its own, but the technique and the carrier do.
    """
    found: list[Paper] = []
    seen: set[str] = set()

    for tier_drug in (drug, None):
        for paper in search(tier_drug, excipient, technique):
            key = paper.doi or paper.pmid
            if key in seen:
                continue
            seen.add(key)
            found.append(paper)
            if len(found) >= want * 3:
                break
        if len(found) >= want * 3:
            break

    verified = [p for p in found if not is_retracted(p.doi)]
    return verified[:want]


def _rank(paper: Paper, drug: str | None, excipient: str | None,
          technique: str | None) -> float:
    title = paper.title.lower()
    score = 0.0
    for term, weight in ((drug, 30.0), (excipient, 25.0), (technique, 20.0)):
        if term and str(term).lower()[:40] in title:
            score += weight
    if paper.is_open_access:
        score += 8.0
    score += min(paper.citations, 200) * 0.05
    try:
        year = int(paper.year)
        score += max(0.0, (year - 2000) * 0.4)
    except (TypeError, ValueError):
        pass
    return round(score, 2)


_RETRACTION_WORDS = ("retraction", "retracted", "withdrawn")


def is_retracted(doi: str) -> bool:
    """True when Crossref marks the work retracted or withdrawn.

    A failure to reach Crossref returns False: a network problem must not
    silently hide every paper. The report states that the check ran.
    """
    if not doi:
        return False
    try:
        clean = security.validate_doi(doi)
    except security.ValidationError:
        return False

    cached = cache.get("crossref-retracted", clean)
    if cached is not None:
        return bool(cached)

    from urllib.parse import quote
    result = security.get_json(f"{CROSSREF}/{quote(clean, safe='')}")
    if not result.ok or not isinstance(result.data, dict):
        return False

    message = result.data.get("message", {})
    if not isinstance(message, dict):
        return False

    flagged = False
    update_to = message.get("update-to", [])
    if isinstance(update_to, list):
        for update in update_to:
            if isinstance(update, dict):
                label = str(update.get("type", "")).lower()
                if any(word in label for word in _RETRACTION_WORDS):
                    flagged = True
    kind = str(message.get("type", "")).lower()
    if any(word in kind for word in _RETRACTION_WORDS):
        flagged = True

    cache.put("crossref-retracted", clean, flagged)
    return flagged
