"""Aqueous solubility prediction.

ESOL (Delaney 2004) is used because it is published, reproducible from
descriptors alone, and its error is well characterised at roughly one log
unit. That error is reported alongside every prediction.
"""
from __future__ import annotations

import math

from core.predictors.descriptors import parse, RDKIT
from core.properties import PropertyRecord

ESOL_SIGMA = 1.0        # log10 units, Delaney's reported RMSE band


def esol_logs(smiles: str, logp: float | None = None) -> float | None:
    """Return log10 of solubility in mol/L, or None if it cannot be computed."""
    mol = parse(smiles)
    if mol is None:
        return None
    try:
        from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors
        clogp = Crippen.MolLogP(mol) if logp is None else float(logp)
        mw = Descriptors.MolWt(mol)
        rb = rdMolDescriptors.CalcNumRotatableBonds(mol)
        heavy = mol.GetNumHeavyAtoms()
        if heavy <= 0:
            return None
        aromatic_atoms = sum(1 for a in mol.GetAtoms() if a.GetIsAromatic())
        ap = aromatic_atoms / heavy
    except Exception:
        return None
    return 0.16 - 0.63 * clogp - 0.0062 * mw + 0.066 * rb - 0.74 * ap


def predict(smiles: str, molecular_weight: float | None = None,
            logp: float | None = None) -> PropertyRecord | None:
    """Solubility in mg/mL with its uncertainty band recorded in the note."""
    logs = esol_logs(smiles, logp)
    if logs is None:
        return None
    mol = parse(smiles)
    if mol is None:
        return None
    if molecular_weight is None:
        from rdkit.Chem import Descriptors
        molecular_weight = Descriptors.MolWt(mol)
    if not molecular_weight or molecular_weight <= 0:
        return None
    try:
        mg_per_ml = (10 ** logs) * molecular_weight
        low = (10 ** (logs - ESOL_SIGMA)) * molecular_weight
        high = (10 ** (logs + ESOL_SIGMA)) * molecular_weight
    except OverflowError:
        return None
    if not math.isfinite(mg_per_ml):
        return None
    return PropertyRecord(
        "solubility", float(mg_per_ml), "mg/mL", "ESOL (Delaney)", "predicted",
        note=f"68% band {low:.3g} to {high:.3g} mg/mL; verify by shake-flask",
    )


def band(smiles: str, molecular_weight: float, logp: float | None = None
         ) -> tuple[float, float] | None:
    logs = esol_logs(smiles, logp)
    if logs is None or molecular_weight <= 0:
        return None
    try:
        return ((10 ** (logs - ESOL_SIGMA)) * molecular_weight,
                (10 ** (logs + ESOL_SIGMA)) * molecular_weight)
    except OverflowError:
        return None
