"""Recorded-shape API responses for offline integration tests.

These mirror the structure PubChem and ChEMBL actually return. Values are
real published properties for the five drugs, so the pipeline is exercised
against realistic physics, not placeholders.
"""

# name -> (cid, pubchem property block, experimental sections, chembl block)
DRUGS = {
    "aspirin": {
        "cid": 2244,
        "props": {
            "MolecularWeight": "180.16", "XLogP": 1.2, "TPSA": 63.6,
            "HBondDonorCount": 1, "HBondAcceptorCount": 4,
            "RotatableBondCount": 3, "Charge": 0,
            "CanonicalSMILES": "CC(=O)OC1=CC=CC=C1C(=O)O",
            "InChIKey": "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
            "MolecularFormula": "C9H8O4",
        },
        "view": {
            "Melting Point": ["135 °C"],
            "Solubility": ["In water, 4.6 mg/mL at 25 °C"],
            "Dissociation Constants": ["pKa = 3.49"],
        },
        "chembl": {"molecule_properties": {"alogp": "1.31", "cx_most_apka": "3.41"},
                   "max_phase": 4},
        "expect_bcs": "I",
    },
    "itraconazole": {
        "cid": 55283,
        "props": {
            "MolecularWeight": "705.6", "XLogP": 5.7, "TPSA": 100.0,
            "HBondDonorCount": 0, "HBondAcceptorCount": 9,
            "RotatableBondCount": 11, "Charge": 0,
            "CanonicalSMILES": (
                "CCC(C)N1C(=O)N(C=N1)C1=CC=C(C=C1)N1CCN(CC1)C1=CC=C(OCC2COC"
                "(CN3C=NC=N3)(O2)C2=CC=C(Cl)C=C2Cl)C=C1"),
            "InChIKey": "VHVPQPYKVGDNFY-DFMJLFEVSA-N",
            "MolecularFormula": "C35H38Cl2N8O4",
        },
        "view": {
            "Melting Point": ["166.2 °C"],
            "Solubility": ["In water, 1 ug/mL at 25 °C"],
            "Dissociation Constants": ["pKa = 3.7"],
        },
        "chembl": {"molecule_properties": {"alogp": "6.18", "cx_most_bpka": "3.70"},
                   "max_phase": 4},
        "expect_bcs": "II",
    },
    "carbamazepine": {
        "cid": 2554,
        "props": {
            "MolecularWeight": "236.27", "XLogP": 2.5, "TPSA": 46.3,
            "HBondDonorCount": 1, "HBondAcceptorCount": 1,
            "RotatableBondCount": 0, "Charge": 0,
            "CanonicalSMILES": "C1=CC2=CC=CC=C2N(C3=CC=CC=C31)C(=O)N",
            "InChIKey": "FFGPTBGBLSHEPO-UHFFFAOYSA-N",
            "MolecularFormula": "C15H12N2O",
        },
        "view": {
            "Melting Point": ["190.2 °C"],
            "Solubility": ["In water, 0.018 mg/mL at 25 °C"],
            "Dissociation Constants": [],
        },
        "chembl": {"molecule_properties": {"alogp": "2.67"}, "max_phase": 4},
        "expect_bcs": "II",
    },
    "metformin": {
        "cid": 4091,
        "props": {
            "MolecularWeight": "129.16", "XLogP": -1.3, "TPSA": 91.5,
            "HBondDonorCount": 3, "HBondAcceptorCount": 1,
            "RotatableBondCount": 2, "Charge": 0,
            "CanonicalSMILES": "CN(C)C(=N)N=C(N)N",
            "InChIKey": "XZWYZXLIPXDOLR-UHFFFAOYSA-N",
            "MolecularFormula": "C4H11N5",
        },
        "view": {
            "Melting Point": ["223 °C"],
            "Solubility": ["In water, 300 mg/mL at 25 °C"],
            "Dissociation Constants": ["pKa = 12.4"],
        },
        "chembl": {"molecule_properties": {"alogp": "-1.43"}, "max_phase": 4},
        "expect_bcs": "III",
    },
    "furosemide": {
        "cid": 3440,
        "props": {
            "MolecularWeight": "330.74", "XLogP": 2.0, "TPSA": 122.0,
            "HBondDonorCount": 4, "HBondAcceptorCount": 6,
            "RotatableBondCount": 5, "Charge": 0,
            "CanonicalSMILES": "C1=COC(=C1)CNC2=CC(=C(C=C2C(=O)O)S(=O)(=O)N)Cl",
            "InChIKey": "ZZUFCTLCJUWOSV-UHFFFAOYSA-N",
            "MolecularFormula": "C12H11ClN2O5S",
        },
        "view": {
            "Melting Point": ["206 °C"],
            "Solubility": ["In water, 0.0149 mg/mL at 25 °C"],
            "Dissociation Constants": ["pKa = 3.9"],
        },
        "chembl": {"molecule_properties": {"alogp": "1.75", "cx_most_apka": "4.25"},
                   "max_phase": 4},
        "expect_bcs": "IV",
    },
}


def pubchem_property_payload(name: str) -> dict:
    entry = DRUGS[name]
    block = dict(entry["props"])
    block["CID"] = entry["cid"]
    return {"PropertyTable": {"Properties": [block]}}


def pubchem_cid_payload(name: str) -> dict:
    return {"IdentifierList": {"CID": [DRUGS[name]["cid"]]}}


def pubchem_view_payload(name: str) -> dict:
    """Build a PUG-View document of the real nested shape."""
    sections = []
    for heading, strings in DRUGS[name]["view"].items():
        sections.append({
            "TOCHeading": heading,
            "Information": [
                {"Value": {"StringWithMarkup": [{"String": s}]}} for s in strings
            ],
        })
    return {"Record": {"Section": [
        {"TOCHeading": "Chemical and Physical Properties",
         "Section": [{"TOCHeading": "Experimental Properties",
                      "Section": sections}]}
    ]}}


def chembl_payload(name: str) -> dict:
    return {"molecules": [DRUGS[name]["chembl"]]}
