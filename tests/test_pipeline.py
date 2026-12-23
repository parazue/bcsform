"""End-to-end pipeline tests against recorded API shapes.

No network. The HTTP layer is replaced so the whole chain -- resolve,
fetch, parse, predict, classify, recommend -- runs deterministically.
"""
import pytest

from core import cache, classify, excipients, resolver, security, strategy
from core.fetchers import chembl, pubchem
from core.predictors import descriptors, solubility as solubility_predictor
from core.properties import PropertyRecord, PropertySet
from tests.fixtures import responses


@pytest.fixture(autouse=True)
def _no_cache_and_no_network(monkeypatch):
    """Point the cache at a scratch file and block all real requests."""
    cache.clear()

    def refuse(*args, **kwargs):
        raise AssertionError("a test attempted a real network call")

    monkeypatch.setattr(security, "get_text", refuse)
    yield
    cache.clear()


def _install_fake_http(monkeypatch, drug: str):
    def fake_get_json(url, params=None, headers=None, timeout=None):
        if "/cids/JSON" in url:
            return security.FetchResult(True, 200,
                                        responses.pubchem_cid_payload(drug))
        if "/property/" in url:
            return security.FetchResult(True, 200,
                                        responses.pubchem_property_payload(drug))
        if "pug_view" in url:
            return security.FetchResult(True, 200,
                                        responses.pubchem_view_payload(drug))
        if "chembl" in url:
            return security.FetchResult(True, 200, responses.chembl_payload(drug))
        return security.FetchResult(False, 404, None, "unexpected URL")

    monkeypatch.setattr(security, "get_json", fake_get_json)


def _build(drug: str) -> tuple[PropertySet, str]:
    entry = responses.DRUGS[drug]
    cid = entry["cid"]
    properties = PropertySet()
    properties.extend(pubchem.properties(cid))
    properties.extend(pubchem.experimental(cid))
    properties.extend(chembl.properties(entry["props"]["InChIKey"]))
    smiles = entry["props"]["CanonicalSMILES"]
    properties.extend(descriptors.compute(smiles))
    record = descriptors.hildebrand(smiles)
    if record is not None:
        properties.add(record)
    if "solubility" not in properties:
        predicted = solubility_predictor.predict(
            smiles, properties.value("molecular_weight"), properties.value("logp"))
        if predicted is not None:
            properties.add(predicted)
    return properties, smiles


DOSES = {"aspirin": 325, "itraconazole": 100, "carbamazepine": 200,
         "metformin": 1000, "furosemide": 40}


@pytest.mark.parametrize("drug", sorted(responses.DRUGS))
def test_pipeline_runs_and_classifies(monkeypatch, drug):
    _install_fake_http(monkeypatch, drug)
    properties, smiles = _build(drug)

    assert properties.value("molecular_weight") is not None
    assert properties.value("solubility") is not None, "solubility must resolve"

    result = classify.classify(properties, dose_mg=DOSES[drug])
    assert result.bcs in ("I", "II", "III", "IV"), result.bcs
    assert result.dose_number is not None and result.dose_number > 0

    accepted, rejected = strategy.recommend(result, properties, DOSES[drug])
    assert accepted, f"no strategy matched for {drug}"
    for item in accepted:
        assert item.mechanism and item.name


@pytest.mark.parametrize("drug", sorted(responses.DRUGS))
def test_expected_class(monkeypatch, drug):
    """The published class must be the tool's answer, or its stated alternative.

    Permeability cannot be predicted reliably from descriptors, so where
    the call is borderline the tool must offer both candidate classes and
    say so, rather than committing to one. A compound whose published
    class is neither candidate is a real failure.
    """
    _install_fake_http(monkeypatch, drug)
    properties, _ = _build(drug)
    result = classify.classify(properties, dose_mg=DOSES[drug])
    expected = responses.DRUGS[drug]["expect_bcs"]
    candidates = {result.bcs, result.bcs_alternative} - {""}
    assert expected in candidates, (
        f"{drug}: got {candidates}, expected {expected}; solubility "
        f"{properties.value('solubility')} mg/mL, D0 {result.dose_number}")
    if result.bcs != expected:
        # If the primary answer is not the published one, the tool must
        # have flagged the uncertainty rather than stated it plainly.
        assert result.bcs_alternative == expected
        assert any("borderline" in c for c in result.caveats), (
            f"{drug}: alternative class offered without a caveat")


@pytest.mark.parametrize("drug", ["aspirin", "metformin", "carbamazepine"])
def test_confident_cases_are_stated_without_hedging(monkeypatch, drug):
    """Where the descriptors are clear, the tool must not hedge."""
    _install_fake_http(monkeypatch, drug)
    properties, _ = _build(drug)
    result = classify.classify(properties, dose_mg=DOSES[drug])
    assert result.bcs == responses.DRUGS[drug]["expect_bcs"]
    assert result.bcs_alternative == "", (
        f"{drug} is a clear case and should not offer an alternative")


def test_measured_permeability_removes_the_hedge(monkeypatch):
    """Supplying a Papp must collapse the two candidates to one."""
    _install_fake_http(monkeypatch, "furosemide")
    properties, _ = _build("furosemide")
    hedged = classify.classify(properties, dose_mg=DOSES["furosemide"])
    assert hedged.bcs_alternative, "furosemide should be borderline on descriptors"

    settled = classify.classify(properties, dose_mg=DOSES["furosemide"],
                                measured_papp=0.4)
    assert settled.permeability_measured is True
    assert settled.bcs == "IV"
    assert settled.bcs_alternative == ""


def test_experimental_solubility_is_preferred_over_esol(monkeypatch):
    _install_fake_http(monkeypatch, "carbamazepine")
    properties, _ = _build("carbamazepine")
    record = properties.get("solubility")
    assert record.method == "experimental"
    assert record.value == pytest.approx(0.018, rel=0.01)


def test_itraconazole_is_solubility_limited_not_rate_limited(monkeypatch):
    _install_fake_http(monkeypatch, "itraconazole")
    properties, _ = _build("itraconazole")
    result = classify.classify(properties, dose_mg=100)
    assert result.dcs == "IIb"
    assert result.limiting_factor == "equilibrium solubility"
    # Size reduction must be rejected with a reason, not silently ranked low.
    _, rejected = strategy.recommend(result, properties, 100)
    rejected_ids = {r.id for r in rejected}
    assert "particle_size_reduction" in rejected_ids
    assert "nanomilling" in rejected_ids


def test_grease_ball_prefers_lipid_over_brick_dust(monkeypatch):
    _install_fake_http(monkeypatch, "itraconazole")
    properties, _ = _build("itraconazole")
    result = classify.classify(properties, dose_mg=100)
    assert result.failure_mode in ("grease ball", "brick dust and grease ball")


def test_polymer_screening_produces_ranked_fits(monkeypatch):
    _install_fake_http(monkeypatch, "carbamazepine")
    properties, smiles = _build("carbamazepine")
    fits = excipients.screen_polymers(smiles, properties.value("melting_point"))
    assert len(fits) >= 10
    distances = [f.distance for f in fits]
    assert distances == sorted(distances), "fits must be ranked by distance"
    assert all(f.blend_tg is not None for f in fits)


def test_compatibility_flags_match_functional_groups(monkeypatch):
    _install_fake_http(monkeypatch, "furosemide")
    _, smiles = _build("furosemide")
    flags = excipients.check_compatibility(smiles)
    ids = {f["id"] for f in flags}
    # Furosemide carries a secondary amine and a carboxylic acid.
    assert "maillard" in ids

    _, aspirin_smiles = _build("aspirin")
    aspirin_flags = {f["id"] for f in excipients.check_compatibility(aspirin_smiles)}
    assert "maillard" not in aspirin_flags, "aspirin has no free amine"


def test_malformed_api_response_does_not_crash(monkeypatch):
    def broken(url, params=None, headers=None, timeout=None):
        return security.FetchResult(True, 200, {"unexpected": [1, 2, 3]})
    monkeypatch.setattr(security, "get_json", broken)
    assert pubchem.properties(2244) == []
    assert pubchem.experimental(2244) == []
    assert chembl.properties("BSYNRYMUTXBXSQ-UHFFFAOYSA-N") == []


def test_network_failure_degrades_rather_than_raising(monkeypatch):
    def down(url, params=None, headers=None, timeout=None):
        return security.FetchResult(False, 0, None, "ConnectError")
    monkeypatch.setattr(security, "get_json", down)
    assert pubchem.resolve_cid("aspirin", "name") is None
    assert pubchem.properties(2244) == []


def test_deeply_nested_view_does_not_recurse_without_limit(monkeypatch):
    node = {"TOCHeading": "Solubility",
            "Information": [{"Value": {"StringWithMarkup":
                                       [{"String": "In water, 1 mg/mL"}]}}]}
    for _ in range(200):
        node = {"TOCHeading": "wrap", "Section": [node]}
    payload = {"Record": {"Section": [node]}}

    def nested(url, params=None, headers=None, timeout=None):
        return security.FetchResult(True, 200, payload)
    monkeypatch.setattr(security, "get_json", nested)
    assert pubchem.experimental(2244) == []     # depth limit holds, no crash


def test_salt_not_proposed_without_an_ionisable_centre(monkeypatch):
    """Carbamazepine is a neutral carboxamide; a salt is not available to it."""
    _install_fake_http(monkeypatch, "carbamazepine")
    properties, _ = _build("carbamazepine")
    result = classify.classify(properties, dose_mg=200)
    accepted, rejected = strategy.recommend(result, properties, 200)

    assert "salt_formation" not in {s.id for s in accepted}
    rejection = next((r for r in rejected if r.id == "salt_formation"), None)
    assert rejection is not None, "the rejection must be explained, not silent"
    assert "ionisable" in rejection.reason.lower()


def test_salt_is_proposed_when_ionisable(monkeypatch):
    """Furosemide carries an acidic pKa, so a salt is on the table."""
    _install_fake_http(monkeypatch, "furosemide")
    properties, _ = _build("furosemide")
    result = classify.classify(properties, dose_mg=40)
    accepted, _ = strategy.recommend(result, properties, 40)
    assert "salt_formation" in {s.id for s in accepted}


# --- PubChem's July 2025 SMILES rename --------------------------------------
# CanonicalSMILES became ConnectivitySMILES and IsomericSMILES became
# AbsoluteSMILES. Requesting the retired names yields no structure, which
# silently disables RDKit, the ESOL fallback and every excipient
# calculation. These tests pin the current names and the fallbacks.

def _payload_with_keys(drug: str, mapping: dict) -> dict:
    """Build a property response using the given SMILES key names."""
    entry = responses.DRUGS[drug]
    block = {k: v for k, v in entry["props"].items()
             if k not in ("CanonicalSMILES", "IsomericSMILES")}
    block["CID"] = entry["cid"]
    block.update(mapping)
    return {"PropertyTable": {"Properties": [block]}}


def test_reads_current_pubchem_smiles_key(monkeypatch):
    """A response using the post-2025 `SMILES` key must be understood."""
    expected = responses.DRUGS["aspirin"]["props"]["CanonicalSMILES"]

    def modern(url, params=None, headers=None, timeout=None):
        if "/property/" in url:
            return security.FetchResult(True, 200, _payload_with_keys(
                "aspirin", {"SMILES": expected}))
        return security.FetchResult(False, 404, None, "x")

    monkeypatch.setattr(security, "get_json", modern)
    values = {r.name: r.value for r in pubchem.properties(2244)}
    assert values.get("smiles") == expected


def test_reads_connectivity_smiles_key(monkeypatch):
    expected = responses.DRUGS["aspirin"]["props"]["CanonicalSMILES"]

    def modern(url, params=None, headers=None, timeout=None):
        if "/property/" in url:
            return security.FetchResult(True, 200, _payload_with_keys(
                "aspirin", {"ConnectivitySMILES": expected}))
        return security.FetchResult(False, 404, None, "x")

    monkeypatch.setattr(security, "get_json", modern)
    values = {r.name: r.value for r in pubchem.properties(2244)}
    assert values.get("smiles") == expected


def test_still_reads_legacy_smiles_key(monkeypatch):
    """Older mirrors still serve the legacy spelling; both must work."""
    _install_fake_http(monkeypatch, "aspirin")
    values = {r.name: r.value for r in pubchem.properties(2244)}
    assert values.get("smiles") == \
        responses.DRUGS["aspirin"]["props"]["CanonicalSMILES"]


def test_resolver_falls_back_when_property_block_has_no_structure(monkeypatch):
    """The regression that broke the deployed app: no SMILES, no pipeline."""
    expected = "CC(=O)OC1=CC=CC=C1C(=O)O"

    def no_structure(url, params=None, headers=None, timeout=None):
        if "/cids/JSON" in url:
            return security.FetchResult(True, 200,
                                        responses.pubchem_cid_payload("aspirin"))
        if "/property/" in url:
            return security.FetchResult(True, 200, _payload_with_keys("aspirin", {}))
        return security.FetchResult(False, 404, None, "x")

    def text_endpoint(url, params=None, timeout=None):
        if "/property/SMILES/TXT" in url:
            return security.FetchResult(True, 200, expected + "\n")
        return security.FetchResult(False, 404, None, "x")

    monkeypatch.setattr(security, "get_json", no_structure)
    monkeypatch.setattr(security, "get_text", text_endpoint)
    identity = resolver.resolve("aspirin", "name")
    assert identity.smiles == expected, "fallback SMILES fetch did not fire"


def test_pipeline_still_classifies_with_only_modern_keys(monkeypatch):
    """End to end on the new key names: a class must still come out."""
    entry = responses.DRUGS["carbamazepine"]
    expected = entry["props"]["CanonicalSMILES"]

    def modern(url, params=None, headers=None, timeout=None):
        if "/cids/JSON" in url:
            return security.FetchResult(True, 200,
                                        responses.pubchem_cid_payload("carbamazepine"))
        if "/property/" in url:
            return security.FetchResult(True, 200, _payload_with_keys(
                "carbamazepine", {"SMILES": expected}))
        if "pug_view" in url:
            return security.FetchResult(True, 200,
                                        responses.pubchem_view_payload("carbamazepine"))
        if "chembl" in url:
            return security.FetchResult(True, 200,
                                        responses.chembl_payload("carbamazepine"))
        return security.FetchResult(False, 404, None, "x")

    monkeypatch.setattr(security, "get_json", modern)
    properties = PropertySet()
    properties.extend(pubchem.properties(entry["cid"]))
    properties.extend(pubchem.experimental(entry["cid"]))
    smiles = properties.value("smiles")
    assert smiles, "no structure resolved"
    properties.extend(descriptors.compute(smiles))
    if "solubility" not in properties:
        predicted = solubility_predictor.predict(
            smiles, properties.value("molecular_weight"), properties.value("logp"))
        if predicted is not None:
            properties.add(predicted)

    result = classify.classify(properties, dose_mg=200)
    assert result.bcs != "unknown", "classification collapsed without a structure"


def test_esol_fires_when_no_experimental_solubility(monkeypatch):
    """With a structure but no measured value, ESOL must fill the gap."""
    entry = responses.DRUGS["itraconazole"]
    expected = entry["props"]["CanonicalSMILES"]

    def no_experimental(url, params=None, headers=None, timeout=None):
        if "/property/" in url:
            return security.FetchResult(True, 200, _payload_with_keys(
                "itraconazole", {"SMILES": expected}))
        if "pug_view" in url:
            return security.FetchResult(True, 200, {"Record": {"Section": []}})
        return security.FetchResult(False, 404, None, "x")

    monkeypatch.setattr(security, "get_json", no_experimental)
    properties = PropertySet()
    properties.extend(pubchem.properties(entry["cid"]))
    properties.extend(pubchem.experimental(entry["cid"]))
    assert "solubility" not in properties
    smiles = properties.value("smiles")
    predicted = solubility_predictor.predict(
        smiles, properties.value("molecular_weight"), properties.value("logp"))
    assert predicted is not None and predicted.method == "predicted"
    properties.add(predicted)
    result = classify.classify(properties, dose_mg=100)
    assert result.bcs != "unknown"


# --- solubility unit parsing -----------------------------------------------
# PubChem publishes aqueous solubility mostly in mg/L. Matching only mg/mL
# drops the measured value and silently substitutes a prediction, which is
# how allopurinol (0.48 mg/mL, low solubility) came back as Class I.

@pytest.mark.parametrize("text,expected", [
    ("In water, 569 mg/L at 25 deg C", 0.569),
    ("In water, 0.57 mg/mL at 25 C", 0.57),
    ("Water solubility: 800 mg/L", 0.8),
    ("5.69e+02 mg/L @ 25 deg C", 0.569),
    ("In water, 1 ug/mL at 25 C", 0.001),
    ("In water, 2.5 g/L", 2.5),
    ("Slightly soluble in water", None),
    ("Soluble in water", None),
    ("In water, 0 mg/L", None),
])
def test_solubility_units(text, expected):
    from core.fetchers.pubchem import _parse_solubility
    result = _parse_solubility(text)
    if expected is None:
        assert result is None
    else:
        assert result == pytest.approx(expected, rel=1e-6)


def test_allopurinol_is_low_solubility_at_300mg(monkeypatch):
    """The regression this fix exists for.

    Allopurinol's measured solubility is about 0.48 mg/mL. FDA places the
    300 mg strength in BCS class IV. With the measured value read correctly
    the tool must not call it highly soluble.
    """
    payload = {"Record": {"Section": [{
        "TOCHeading": "Solubility",
        "Information": [{"Value": {"StringWithMarkup":
                                   [{"String": "In water, 480 mg/L at 25 deg C"}]}}],
    }]}}

    def view(url, params=None, headers=None, timeout=None):
        if "pug_view" in url:
            return security.FetchResult(True, 200, payload)
        return security.FetchResult(False, 404, None, "x")

    monkeypatch.setattr(security, "get_json", view)
    records = {r.name: r for r in pubchem.experimental(2094)}
    assert "solubility" in records
    assert records["solubility"].value == pytest.approx(0.48, rel=1e-3)
    assert records["solubility"].method == "experimental"

    properties = PropertySet()
    properties.add(records["solubility"])
    properties.add(PropertyRecord("logp", -1.8, "", "literature", "experimental"))
    properties.add(PropertyRecord("tpsa", 70.0, "", "literature", "experimental"))
    properties.add(PropertyRecord("hbd", 2, "", "literature", "experimental"))
    properties.add(PropertyRecord("molecular_weight", 136.1, "g/mol",
                                  "literature", "experimental"))

    result = classify.classify(properties, dose_mg=300)
    assert result.solubility_class == "low", (
        f"D0 {result.dose_number} should exceed 1 at 300 mg")
    assert result.bcs in ("II", "IV")


def test_predicted_solubility_warns_across_a_wider_band(monkeypatch):
    """ESOL carries ~1 log unit, so a D0 within 10x of the boundary warns."""
    properties = PropertySet()
    properties.add(PropertyRecord("solubility", 2.0, "mg/mL", "ESOL", "predicted"))
    properties.add(PropertyRecord("logp", 1.0, "", "test", "experimental"))
    properties.add(PropertyRecord("tpsa", 60.0, "", "test", "experimental"))
    # D0 = (200/250)/2.0 = 0.4, comfortably "soluble" but within one log
    # unit of the boundary.
    result = classify.classify(properties, dose_mg=200)
    assert any("log unit" in c for c in result.caveats)
