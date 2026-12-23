"""Standalone pharmaceutical calculators.

Every function validates its inputs and returns None rather than raising
on a value that has no physical meaning, so a typo in the interface cannot
produce a confident wrong number.
"""
from __future__ import annotations

import math
from dataclasses import dataclass


def _finite(value) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


# --- biopharmaceutics -------------------------------------------------------

def dose_number(dose_mg, solubility_mg_ml, volume_ml=250.0) -> float | None:
    dose = _finite(dose_mg)
    solubility = _finite(solubility_mg_ml)
    volume = _finite(volume_ml)
    if None in (dose, solubility, volume) or solubility <= 0 or volume <= 0:
        return None
    if dose < 0:
        return None
    result = (dose / volume) / solubility
    return result if math.isfinite(result) else None


def dissolution_number(solubility_mg_ml, diffusivity_cm2_s, radius_cm,
                       density_g_cm3, residence_s=10800.0) -> float | None:
    """Dn compares dissolution time to intestinal residence time."""
    values = [_finite(v) for v in (solubility_mg_ml, diffusivity_cm2_s,
                                   radius_cm, density_g_cm3, residence_s)]
    if any(v is None or v <= 0 for v in values):
        return None
    cs, d, r, rho, t = values
    # Cs is mg/mL = g/L; convert to g/cm3 for consistency with density.
    cs_g_cm3 = cs / 1000.0
    return (3 * d * cs_g_cm3 * t) / (r * r * rho)


def absorption_number(permeability_cm_s, radius_cm=1.0,
                      residence_s=10800.0) -> float | None:
    values = [_finite(v) for v in (permeability_cm_s, radius_cm, residence_s)]
    if any(v is None or v <= 0 for v in values):
        return None
    peff, r, t = values
    return (peff * t) / r


def maximum_absorbable_dose(solubility_mg_ml, permeability_cm_s,
                            volume_ml=250.0, residence_s=14400.0) -> float | None:
    """MAD in mg. A dose above this cannot be fully absorbed."""
    values = [_finite(v) for v in (solubility_mg_ml, permeability_cm_s,
                                   volume_ml, residence_s)]
    if any(v is None or v <= 0 for v in values):
        return None
    cs, peff, volume, t = values
    # Ka from Peff with a small-intestinal radius of 1.75 cm.
    ka = (2 * peff) / 1.75
    result = ka * cs * volume * t
    return result if math.isfinite(result) else None


def ostwald_freundlich(bulk_solubility, radius_nm, surface_energy_mj_m2=30.0,
                       molar_volume_cm3=200.0, temperature_k=310.15) -> float | None:
    """Apparent solubility of a small particle. Returns the same units in."""
    values = [_finite(v) for v in (bulk_solubility, radius_nm,
                                   surface_energy_mj_m2, molar_volume_cm3,
                                   temperature_k)]
    if any(v is None or v <= 0 for v in values):
        return None
    cs, radius_nm, gamma_mj, vm_cm3, temperature = values
    gamma = gamma_mj / 1000.0                 # mJ/m2 to J/m2
    vm = vm_cm3 * 1e-6                        # cm3/mol to m3/mol
    radius = radius_nm * 1e-9
    exponent = (2 * gamma * vm) / (8.314 * temperature * radius)
    if not math.isfinite(exponent) or exponent > 50:
        return None
    result = cs * math.exp(exponent)
    return result if math.isfinite(result) else None


# --- dissolution ------------------------------------------------------------

def f2_similarity(reference: list, test: list) -> dict:
    """f2 with the validity checks that are usually skipped."""
    try:
        ref = [float(v) for v in reference]
        tst = [float(v) for v in test]
    except (TypeError, ValueError):
        return {"f2": None, "error": "All values must be numbers."}
    if not all(math.isfinite(v) for v in ref + tst):
        return {"f2": None, "error": "All values must be finite numbers."}
    if len(ref) != len(tst):
        return {"f2": None, "error": "Both profiles need the same number of points."}
    if len(ref) < 3:
        return {"f2": None, "error": "At least three time points are needed."}
    if any(v < 0 or v > 110 for v in ref + tst):
        return {"f2": None, "error": "Values must be percentages between 0 and 110."}

    n = len(ref)
    total = sum((r - t) ** 2 for r, t in zip(ref, tst))
    inner = 1 + total / n
    if inner <= 0 or not math.isfinite(inner):
        return {"f2": None, "error": "Profiles differ too widely to compare."}
    f2 = 50 * math.log10(100 / math.sqrt(inner))
    if not math.isfinite(f2):
        return {"f2": None, "error": "Profiles differ too widely to compare."}

    warnings = []
    above_85 = sum(1 for v in ref if v > 85)
    if above_85 > 1:
        warnings.append(
            "More than one point is above 85% dissolved; only the first such "
            "point should be included in the f2 calculation.")
    if max(ref) < 85 and max(tst) < 85:
        warnings.append("Neither profile reaches 85%; f2 may not be meaningful.")
    verdict = "similar" if f2 >= 50 else "not similar"
    return {"f2": round(f2, 2), "verdict": verdict, "warnings": warnings,
            "error": None}


def f1_difference(reference: list, test: list) -> float | None:
    try:
        ref = [float(v) for v in reference]
        tst = [float(v) for v in test]
    except (TypeError, ValueError):
        return None
    if len(ref) != len(tst) or not ref or sum(ref) == 0:
        return None
    if not all(math.isfinite(v) for v in ref + tst):
        return None
    result = 100 * sum(abs(r - t) for r, t in zip(ref, tst)) / sum(ref)
    return round(result, 2) if math.isfinite(result) else None


def dissolution_efficiency(times: list, percents: list,
                           maximum: float = 100.0) -> float | None:
    """Area under the curve as a percentage of the maximum rectangle."""
    try:
        t = [float(v) for v in times]
        y = [float(v) for v in percents]
    except (TypeError, ValueError):
        return None
    if len(t) != len(y) or len(t) < 2 or maximum <= 0:
        return None
    if any(t[i] >= t[i + 1] for i in range(len(t) - 1)):
        return None
    area = sum((t[i + 1] - t[i]) * (y[i] + y[i + 1]) / 2 for i in range(len(t) - 1))
    span = (t[-1] - t[0]) * maximum
    if span <= 0:
        return None
    return round(100 * area / span, 2)


@dataclass
class ModelFit:
    model: str
    r2: float
    r2_adjusted: float
    aic: float
    parameters: dict


def fit_release_models(times: list, percents: list) -> list[ModelFit]:
    """Fit the standard release models and rank them by AIC, not R2 alone.

    R2 always improves with more parameters, so ranking on it alone
    systematically favours Korsmeyer-Peppas. AIC penalises the extra term.
    """
    try:
        t = [float(v) for v in times]
        y = [float(v) for v in percents]
    except (TypeError, ValueError):
        return []
    pairs = [(a, b) for a, b in zip(t, y) if a >= 0 and b >= 0]
    if len(pairs) < 4:
        return []
    t = [p[0] for p in pairs]
    y = [p[1] for p in pairs]

    fits: list[ModelFit] = []

    def linear(xs, ys):
        n = len(xs)
        mx, my = sum(xs) / n, sum(ys) / n
        sxx = sum((x - mx) ** 2 for x in xs)
        if sxx == 0:
            return None
        slope = sum((x - mx) * (yy - my) for x, yy in zip(xs, ys)) / sxx
        intercept = my - slope * mx
        return slope, intercept

    def quality(ys, predicted, params):
        n = len(ys)
        mean = sum(ys) / n
        ss_tot = sum((v - mean) ** 2 for v in ys)
        ss_res = sum((v - p) ** 2 for v, p in zip(ys, predicted))
        if ss_tot == 0:
            return None
        r2 = 1 - ss_res / ss_tot
        denominator = n - params - 1
        r2_adj = (1 - (1 - r2) * (n - 1) / denominator) if denominator > 0 else r2
        residual = max(ss_res, 1e-12)
        aic = n * math.log(residual / n) + 2 * (params + 1)
        return r2, r2_adj, aic

    # Zero order
    fit = linear(t, y)
    if fit:
        slope, intercept = fit
        predicted = [slope * x + intercept for x in t]
        q = quality(y, predicted, 1)
        if q:
            fits.append(ModelFit("Zero order", round(q[0], 4), round(q[1], 4),
                                 round(q[2], 2), {"k0": round(slope, 4)}))

    # First order, on log of remaining fraction
    remaining = [(x, 100 - v) for x, v in zip(t, y) if 0 < v < 100]
    if len(remaining) >= 4:
        xs = [p[0] for p in remaining]
        logs = [math.log10(p[1]) for p in remaining]
        fit = linear(xs, logs)
        if fit:
            slope, intercept = fit
            predicted = [slope * x + intercept for x in xs]
            q = quality(logs, predicted, 1)
            if q:
                fits.append(ModelFit("First order", round(q[0], 4), round(q[1], 4),
                                     round(q[2], 2), {"k1": round(-slope * 2.303, 5)}))

    # Higuchi, against the square root of time
    roots = [math.sqrt(x) for x in t]
    fit = linear(roots, y)
    if fit:
        slope, intercept = fit
        predicted = [slope * x + intercept for x in roots]
        q = quality(y, predicted, 1)
        if q:
            fits.append(ModelFit("Higuchi", round(q[0], 4), round(q[1], 4),
                                 round(q[2], 2), {"kH": round(slope, 4)}))

    # Hixson-Crowell
    hc = [(x, 100 ** (1 / 3) - max(100 - v, 0) ** (1 / 3)) for x, v in zip(t, y)]
    fit = linear([p[0] for p in hc], [p[1] for p in hc])
    if fit:
        slope, intercept = fit
        predicted = [slope * p[0] + intercept for p in hc]
        q = quality([p[1] for p in hc], predicted, 1)
        if q:
            fits.append(ModelFit("Hixson-Crowell", round(q[0], 4), round(q[1], 4),
                                 round(q[2], 2), {"kHC": round(slope, 5)}))

    # Korsmeyer-Peppas, fitted on the portion below 60% released
    kp = [(x, v) for x, v in zip(t, y) if x > 0 and 0 < v <= 60]
    if len(kp) >= 4:
        xs = [math.log10(p[0]) for p in kp]
        ys = [math.log10(p[1]) for p in kp]
        fit = linear(xs, ys)
        if fit:
            slope, intercept = fit
            predicted = [slope * x + intercept for x in xs]
            q = quality(ys, predicted, 2)
            if q:
                mechanism = ("Fickian diffusion" if slope <= 0.45
                             else "anomalous transport" if slope < 0.89
                             else "case II transport")
                fits.append(ModelFit(
                    "Korsmeyer-Peppas", round(q[0], 4), round(q[1], 4),
                    round(q[2], 2),
                    {"n": round(slope, 3), "mechanism": mechanism}))

    fits.sort(key=lambda f: f.aic)
    return fits


# --- powder properties ------------------------------------------------------

def carr_index(bulk_density, tapped_density) -> dict:
    bulk = _finite(bulk_density)
    tapped = _finite(tapped_density)
    if None in (bulk, tapped) or bulk <= 0 or tapped <= 0 or tapped < bulk:
        return {"carr": None, "hausner": None, "flow": "",
                "error": "Tapped density must be at or above bulk density."}
    carr = 100 * (tapped - bulk) / tapped
    hausner = tapped / bulk
    if carr <= 10:
        flow = "excellent"
    elif carr <= 15:
        flow = "good"
    elif carr <= 20:
        flow = "fair"
    elif carr <= 25:
        flow = "passable"
    elif carr <= 31:
        flow = "poor"
    elif carr <= 37:
        flow = "very poor"
    else:
        flow = "very very poor"
    return {"carr": round(carr, 1), "hausner": round(hausner, 2),
            "flow": flow, "error": None}


def angle_of_repose(height_cm, radius_cm) -> float | None:
    height = _finite(height_cm)
    radius = _finite(radius_cm)
    if None in (height, radius) or radius <= 0 or height <= 0:
        return None
    result = math.degrees(math.atan(height / radius))
    return round(result, 1) if math.isfinite(result) else None


# --- formulation arithmetic -------------------------------------------------

def scale_batch(formula: dict, from_units: float, to_units: float) -> dict | None:
    """Scale a per-unit formula to a new batch size."""
    start = _finite(from_units)
    end = _finite(to_units)
    if None in (start, end) or start <= 0 or end <= 0:
        return None
    factor = end / start
    scaled = {}
    for name, amount in formula.items():
        value = _finite(amount)
        if value is None:
            return None
        scaled[str(name)[:80]] = round(value * factor, 4)
    return scaled
