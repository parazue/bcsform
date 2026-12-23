"""openFDA and DailyMed. US government data, public domain, no key."""
from __future__ import annotations

from typing import Any

from core import cache, security

FDA = "https://api.fda.gov"


def _escape_lucene(term: str) -> str:
    """Quote a term for an openFDA search expression.

    openFDA uses Lucene syntax. The validated term cannot contain quotes or
    backslashes, but we escape defensively so a future change to the
    validator cannot turn into query injection here.
    """
    cleaned = term.replace("\\", "").replace('"', "")
    return f'"{cleaned}"'


def approved_products(name: str) -> list[dict]:
    """Dosage forms, routes and strengths of approved products."""
    value = security.validate_name(name)
    cached = cache.get("fda-products", value.lower())
    if cached is not None:
        return cached

    result = security.get_json(
        f"{FDA}/drug/drugsfda.json",
        params={"search": f"products.active_ingredients.name:{_escape_lucene(value)}",
                "limit": 20},
    )
    rows: list[dict] = []
    if result.ok and isinstance(result.data, dict):
        for entry in result.data.get("results", [])[:20]:
            sponsor = entry.get("sponsor_name", "")
            for product in entry.get("products", [])[:10]:
                strengths = ", ".join(
                    str(a.get("strength", ""))[:40]
                    for a in product.get("active_ingredients", [])[:4]
                )
                rows.append({
                    "brand": str(product.get("brand_name", ""))[:80],
                    "form": str(product.get("dosage_form", ""))[:60],
                    "route": str(product.get("route", ""))[:40],
                    "strength": strengths[:80],
                    "status": str(product.get("marketing_status", ""))[:40],
                    "sponsor": str(sponsor)[:80],
                })
    # Deduplicate on the visible fields.
    seen, unique = set(), []
    for row in rows:
        signature = (row["form"], row["route"], row["strength"])
        if signature not in seen:
            seen.add(signature)
            unique.append(row)
    cache.put("fda-products", value.lower(), unique[:25])
    return unique[:25]


def inactive_ingredients(name: str) -> list[str]:
    """Excipients used in marketed products carrying this active."""
    value = security.validate_name(name)
    cached = cache.get("fda-excipients", value.lower())
    if cached is not None:
        return cached

    result = security.get_json(
        f"{FDA}/drug/label.json",
        params={"search": f"openfda.generic_name:{_escape_lucene(value)}", "limit": 5},
    )
    names: list[str] = []
    if result.ok and isinstance(result.data, dict):
        for entry in result.data.get("results", [])[:5]:
            for block in entry.get("inactive_ingredient", [])[:4]:
                if isinstance(block, str):
                    names.append(block[:600])
    cache.put("fda-excipients", value.lower(), names)
    return names


def adverse_event_count(name: str) -> int | None:
    value = security.validate_name(name)
    result = security.get_json(
        f"{FDA}/drug/event.json",
        params={"search": f"patient.drug.medicinalproduct:{_escape_lucene(value)}",
                "limit": 1},
    )
    if result.ok and isinstance(result.data, dict):
        total = result.data.get("meta", {}).get("results", {}).get("total")
        if isinstance(total, int):
            return total
    return None
