"""Permeability estimate from descriptors, with its uncertainty stated.

There is no open model that predicts a Caco-2 Papp reliably enough to
assign a BCS permeability class with confidence. Rather than pretend
otherwise, this module uses a published absorption model -- Egan's
"egg" (Egan, Merz and Baldwin, J Med Chem 2000) -- and returns three
states, including an explicit `uncertain`. The classifier then reports
both possible BCS classes rather than committing to one.

Getting this wrong in either direction is costly: calling a Class II
compound Class IV sends the user down a permeability route it does not
need, and the reverse hides a real absorption barrier.
"""
from __future__ import annotations

from core.properties import PropertyRecord

# Egan's absorption ellipse, stated as bounds. A compound comfortably
# inside behaves as well absorbed; outside, poorly.
EGAN_TPSA_MAX = 131.6
EGAN_LOGP_MIN = -1.0
EGAN_LOGP_MAX = 5.88

# Width of the band either side of the boundary that counts as uncertain.
TPSA_MARGIN = 20.0
LOGP_MARGIN = 0.5

# Papp thresholds in 1e-6 cm/s against a reference standard such as
# metoprolol, used only when a measured value is supplied.
HIGH_PAPP = 10.0
LOW_PAPP = 1.0


def _number(value) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if number == number else None


def estimate(tpsa, logp, hbd=None, molecular_weight=None) -> PropertyRecord | None:
    """Return high, uncertain or low, with the reason recorded."""
    tpsa_value = _number(tpsa)
    logp_value = _number(logp)
    if tpsa_value is None or logp_value is None:
        return None

    hbd_value = _number(hbd) or 0.0
    mw_value = _number(molecular_weight) or 0.0

    outside = (tpsa_value > EGAN_TPSA_MAX
               or logp_value < EGAN_LOGP_MIN
               or logp_value > EGAN_LOGP_MAX)

    near_edge = (tpsa_value > EGAN_TPSA_MAX - TPSA_MARGIN
                 or logp_value < EGAN_LOGP_MIN + LOGP_MARGIN
                 or logp_value > EGAN_LOGP_MAX - LOGP_MARGIN)

    # Several hydrogen-bond donors, or a large molecule, push a borderline
    # compound towards the uncertain band rather than a confident call.
    if hbd_value >= 4 or mw_value > 500:
        near_edge = True

    if outside:
        label = "low"
        reason = (f"TPSA {tpsa_value:.0f} and logP {logp_value:.1f} fall outside "
                  "Egan's absorption range")
    elif near_edge:
        label = "uncertain"
        reason = (f"TPSA {tpsa_value:.0f} and logP {logp_value:.1f} sit near the "
                  "edge of Egan's absorption range, so permeability could go "
                  "either way")
    else:
        label = "high"
        reason = (f"TPSA {tpsa_value:.0f} and logP {logp_value:.1f} sit well "
                  "inside Egan's absorption range")

    return PropertyRecord("permeability_class", label, "",
                          "Egan absorption model", "predicted", note=reason)


def from_papp(papp) -> str:
    value = _number(papp)
    if value is None:
        return "uncertain"
    if value >= HIGH_PAPP:
        return "high"
    if value <= LOW_PAPP:
        return "low"
    return "moderate"
