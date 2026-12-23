"""RDKit descriptors and group-contribution estimates computed locally."""
from __future__ import annotations

from typing import Any

from core.properties import PropertyRecord

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors
    RDLogger.DisableLog("rdApp.*")
    RDKIT = True
except ImportError:      # the app still runs, with fewer fields
    RDKIT = False

MAX_ATOMS = 300          # refuse pathological input before RDKit sees it


def parse(smiles: str) -> Any | None:
    if not RDKIT or not smiles:
        return None
    if len(smiles) > 600:
        return None
    try:
        mol = Chem.MolFromSmiles(smiles)
    except Exception:
        return None
    if mol is None or mol.GetNumAtoms() > MAX_ATOMS:
        return None
    return mol


def compute(smiles: str) -> list[PropertyRecord]:
    mol = parse(smiles)
    if mol is None:
        return []
    source, method = "RDKit", "estimated"
    values = [
        ("molecular_weight", Descriptors.MolWt(mol), "g/mol"),
        ("logp", Crippen.MolLogP(mol), ""),
        ("tpsa", rdMolDescriptors.CalcTPSA(mol), "A^2"),
        ("hbd", rdMolDescriptors.CalcNumHBD(mol), ""),
        ("hba", rdMolDescriptors.CalcNumHBA(mol), ""),
        ("rotatable_bonds", rdMolDescriptors.CalcNumRotatableBonds(mol), ""),
        ("aromatic_rings", rdMolDescriptors.CalcNumAromaticRings(mol), ""),
        ("heavy_atoms", mol.GetNumHeavyAtoms(), ""),
        ("fraction_csp3", rdMolDescriptors.CalcFractionCSP3(mol), ""),
        ("molar_refractivity", Crippen.MolMR(mol), ""),
    ]
    return [PropertyRecord(name, float(value), unit, source, method)
            for name, value, unit in values]


# Fedors group contributions for the Hildebrand solubility parameter,
# approximated from atom and ring counts. Reported as an estimate only.
def hildebrand(smiles: str) -> PropertyRecord | None:
    mol = parse(smiles)
    if mol is None:
        return None
    try:
        molar_volume = Descriptors.MolMR(mol) * 1.6       # rough cm3/mol
        cohesive = 0.0
        for atom in mol.GetAtoms():
            symbol = atom.GetSymbol()
            cohesive += {"C": 4700, "N": 12000, "O": 10000, "S": 13000,
                         "F": 4000, "Cl": 11600, "Br": 15000,
                         "I": 19000, "P": 12000}.get(symbol, 3000)
        for _ in range(rdMolDescriptors.CalcNumRings(mol)):
            cohesive += 1050
        if molar_volume <= 0:
            return None
        delta = (cohesive / molar_volume) ** 0.5
    except Exception:
        return None
    if not (5 < delta < 60):
        return None
    return PropertyRecord("hildebrand", float(delta), "MPa^0.5",
                          "Fedors group contribution", "estimated")


def has_functional_group(smiles: str, smarts: str) -> bool:
    mol = parse(smiles)
    if mol is None or not RDKIT:
        return False
    try:
        pattern = Chem.MolFromSmarts(smarts)
    except Exception:
        return False
    if pattern is None:
        return False
    try:
        return mol.HasSubstructMatch(pattern)
    except Exception:
        return False
