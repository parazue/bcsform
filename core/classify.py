"""BCS, BDDCS and DCS classification, with the weakest input named.

Dose Number follows Amidon: D0 = (dose / 250 mL) / lowest solubility over
pH 1.2 to 6.8. A compound is highly soluble when its highest strength
dissolves in 250 mL across that range, i.e. D0 <= 1.
"""
from __future__ import annotations

from dataclasses import dataclass, field

from core.properties import PropertySet
from core.predictors import permeability

REFERENCE_VOLUME_ML = 250.0


def _number(value) -> float | None:
    """Coerce to a finite float, or None.

    A fetcher or a user override can put any type into a PropertyRecord,
    so nothing downstream may assume a number without checking.
    """
    if value is None or isinstance(value, bool):
        return None
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    if number != number or number in (float("inf"), float("-inf")):
        return None
    return number

# Developability Classification System: the IIa / IIb split turns on
# whether dissolution rate or equilibrium solubility is limiting. The
# solubility-limited absorbable dose compares the dose to what can dissolve
# in the small-intestinal volume over the transit time.
SIVA_VOLUME_ML = 500.0


@dataclass
class Classification:
    bcs: str = "unknown"
    bcs_alternative: str = ""
    permeability_measured: bool = False
    bddcs: str = "unknown"
    dcs: str = "unknown"
    dose_number: float | None = None
    solubility_class: str = "unknown"
    permeability_class: str = "unknown"
    limiting_factor: str = "unknown"
    failure_mode: str = ""
    weakest_input: str = ""
    caveats: list[str] = field(default_factory=list)
    flags: dict = field(default_factory=dict)

    @property
    def confident(self) -> bool:
        return not self.caveats


def dose_number(dose_mg: float, solubility_mg_ml: float,
                volume_ml: float = REFERENCE_VOLUME_ML) -> float | None:
    if solubility_mg_ml is None or solubility_mg_ml <= 0 or volume_ml <= 0:
        return None
    return (dose_mg / volume_ml) / solubility_mg_ml


def _solubility_class(d0: float | None) -> str:
    if d0 is None:
        return "unknown"
    return "high" if d0 <= 1.0 else "low"


def _developability_split(dose_mg: float, solubility_mg_ml: float) -> str:
    """IIa is dissolution-rate limited, IIb is solubility limited."""
    dissolvable = solubility_mg_ml * SIVA_VOLUME_ML
    if dissolvable <= 0:
        return "unknown"
    return "IIa" if dissolvable >= dose_mg else "IIb"


def classify(properties: PropertySet, dose_mg: float,
             measured_papp: float | None = None,
             metabolism: str | None = None) -> Classification:
    """Return the three classifications and the honest caveats."""
    result = Classification()

    safe_dose = _number(dose_mg)
    if safe_dose is None or safe_dose <= 0:
        result.caveats.append("Dose must be a positive number.")
        return result
    dose_mg = safe_dose

    solubility = _number(properties.value("solubility"))
    logp = _number(properties.value("logp"))
    tpsa = _number(properties.value("tpsa"))
    hbd = _number(properties.value("hbd"))
    mw = _number(properties.value("molecular_weight"))
    melting = _number(properties.value("melting_point"))

    # --- solubility axis ---
    if solubility is not None and solubility > 0:
        result.dose_number = dose_number(dose_mg, solubility)
        result.solubility_class = _solubility_class(result.dose_number)
    else:
        result.caveats.append("No aqueous solubility value could be obtained.")

    # --- permeability axis ---
    measured_papp = _number(measured_papp)
    if measured_papp is not None and measured_papp > 0:
        result.permeability_class = permeability.from_papp(measured_papp)
        result.permeability_measured = True
    else:
        estimate = permeability.estimate(tpsa, logp, hbd, mw)
        if estimate is not None:
            result.permeability_class = str(estimate.value)
            result.caveats.append(
                "Permeability is estimated from descriptors, not measured "
                f"({estimate.note}). A Caco-2 or PAMPA measurement would "
                "settle it.")
        else:
            result.caveats.append("Permeability could not be estimated.")

    # --- BCS ---
    soluble = result.solubility_class == "high"
    # An uncertain permeability leans high, because most orally dosed
    # molecules are reasonably permeable, but the alternative class is
    # reported alongside so the user is never shown one answer where the
    # evidence supports two.
    permeable = result.permeability_class in ("high", "moderate", "uncertain")

    def _bcs_for(is_soluble: bool, is_permeable: bool) -> str:
        if is_soluble and is_permeable:
            return "I"
        if not is_soluble and is_permeable:
            return "II"
        if is_soluble and not is_permeable:
            return "III"
        return "IV"

    if result.solubility_class != "unknown" and result.permeability_class != "unknown":
        result.bcs = _bcs_for(soluble, permeable)
        if result.permeability_class == "uncertain":
            result.bcs_alternative = _bcs_for(soluble, False)
            result.caveats.append(
                f"Permeability is borderline, so this could be Class "
                f"{result.bcs} or Class {result.bcs_alternative}. "
                "Measure permeability before committing to a strategy.")

    # --- DCS refinement for class II ---
    if result.bcs == "II" and solubility:
        result.dcs = _developability_split(dose_mg, solubility)
    elif result.bcs in ("I", "III", "IV"):
        result.dcs = result.bcs

    # --- BDDCS ---
    # Without metabolism data this stays unknown rather than being guessed:
    # BDDCS turns on extent of metabolism, which no descriptor supplies.
    if metabolism in ("extensive", "poor"):
        extensive = metabolism == "extensive"
        if soluble:
            result.bddcs = "1" if extensive else "3"
        else:
            result.bddcs = "2" if extensive else "4"
    else:
        result.caveats.append(
            "BDDCS needs the extent of metabolism, which was not supplied.")

    # --- limiting factor and failure mode ---
    if result.bcs == "I":
        result.limiting_factor = "none"
    elif result.bcs == "II":
        result.limiting_factor = ("dissolution rate" if result.dcs == "IIa"
                                  else "equilibrium solubility")
    elif result.bcs == "III":
        result.limiting_factor = "permeability"
    elif result.bcs == "IV":
        result.limiting_factor = "solubility and permeability"

    # Brick dust versus grease ball: these need opposite fixes, so naming
    # which applies is more useful than the class alone.
    if result.bcs in ("II", "IV") and logp is not None:
        if melting is not None and melting >= 200 and logp < 4:
            result.failure_mode = "brick dust"
        elif logp >= 4 and (melting is None or melting < 200):
            result.failure_mode = "grease ball"
        elif melting is not None and melting >= 200 and logp >= 4:
            result.failure_mode = "brick dust and grease ball"

    # --- developability filters ---
    if all(v is not None for v in (mw, logp, hbd)):
        hba = _number(properties.value("hba")) or 0
        result.flags["lipinski_violations"] = sum([
            mw > 500, logp > 5, hbd > 5, hba > 10,
        ])
    rotatable = _number(properties.value("rotatable_bonds"))
    if rotatable is not None and tpsa is not None:
        result.flags["veber_pass"] = bool(rotatable <= 10 and tpsa <= 140)
    if mw is not None and logp is not None:
        result.flags["gsk_4_400"] = bool(mw <= 400 and logp <= 4)

    # --- weakest link ---
    weakest = properties.weakest(["solubility", "logp", "melting_point",
                                  "molecular_weight"])
    if weakest is not None and weakest.method in ("predicted", "estimated"):
        result.weakest_input = (
            f"{weakest.name.replace('_', ' ')} is {weakest.method} "
            f"({weakest.source})")

    # A borderline call built on a predicted solubility deserves a warning,
    # because one log unit of error moves the class.
    solubility_record = properties.get("solubility")
    if (result.dose_number is not None and 0.1 <= result.dose_number <= 10.0
            and solubility_record is not None
            and solubility_record.method in ("predicted", "estimated")):
        result.caveats.append(
            "Dose Number rests on a predicted solubility, which carries about "
            "one log unit of error \u2014 enough to move this compound across "
            "the class boundary. Measure solubility at pH 1.2, 4.5 and 6.8 "
            "before acting on this.")

    return result
