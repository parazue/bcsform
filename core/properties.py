"""Property records carrying their own provenance.

A number without its origin is not usable in formulation work, so every
value in this application is stored as a PropertyRecord and never as a bare
float. The classification layer reads `method` to decide what it may claim.
"""
from __future__ import annotations

from dataclasses import dataclass, field, asdict
from datetime import datetime, timezone
from typing import Any, Iterable

# Ordered worst to best. Later entries win when two sources disagree.
METHOD_RANK = {
    "predicted": 1,
    "estimated": 2,
    "curated": 3,
    "experimental": 4,
    "user": 5,
}

CONFIDENCE_BY_METHOD = {
    "predicted": "low",
    "estimated": "low",
    "curated": "medium",
    "experimental": "high",
    "user": "high",
}


@dataclass(frozen=True)
class PropertyRecord:
    name: str
    value: Any
    unit: str = ""
    source: str = ""
    method: str = "predicted"
    note: str = ""
    retrieved: str = field(
        default_factory=lambda: datetime.now(timezone.utc).strftime("%Y-%m-%d")
    )

    @property
    def confidence(self) -> str:
        return CONFIDENCE_BY_METHOD.get(self.method, "low")

    @property
    def rank(self) -> int:
        return METHOD_RANK.get(self.method, 0)

    def display(self) -> str:
        if isinstance(self.value, float):
            text = f"{self.value:.4g}"
        else:
            text = str(self.value)
        return f"{text} {self.unit}".strip()

    def as_dict(self) -> dict:
        data = asdict(self)
        data["confidence"] = self.confidence
        return data


class PropertySet:
    """Holds the best record per property name, with the losers kept."""

    def __init__(self) -> None:
        self._best: dict[str, PropertyRecord] = {}
        self._all: list[PropertyRecord] = []

    def add(self, record: PropertyRecord | None) -> None:
        if record is None or record.value is None:
            return
        self._all.append(record)
        current = self._best.get(record.name)
        if current is None or record.rank > current.rank:
            self._best[record.name] = record

    def extend(self, records: Iterable[PropertyRecord | None]) -> None:
        for record in records:
            self.add(record)

    def get(self, name: str) -> PropertyRecord | None:
        return self._best.get(name)

    def value(self, name: str, default: Any = None) -> Any:
        record = self._best.get(name)
        return default if record is None else record.value

    def override(self, name: str, value: Any, unit: str = "") -> None:
        """A measured value from the user outranks everything fetched."""
        self.add(PropertyRecord(name, value, unit, "user entry", "user"))

    def names(self) -> list[str]:
        return sorted(self._best)

    def alternatives(self, name: str) -> list[PropertyRecord]:
        best = self._best.get(name)
        return [r for r in self._all if r.name == name and r is not best]

    def weakest(self, among: Iterable[str]) -> PropertyRecord | None:
        """The least reliable record among the named properties."""
        present = [self._best[n] for n in among if n in self._best]
        if not present:
            return None
        return min(present, key=lambda r: r.rank)

    def table(self) -> list[dict]:
        return [self._best[n].as_dict() for n in self.names()]

    def __contains__(self, name: str) -> bool:
        return name in self._best

    def __len__(self) -> int:
        return len(self._best)
