"""Correctness tests for the scientific logic."""
import math

import pytest

from core import calculators, classify, excipients, evidence, resolver
from core.properties import PropertyRecord, PropertySet


class TestPropertyProvenance:
    def test_experimental_outranks_predicted(self):
        properties = PropertySet()
        properties.add(PropertyRecord("solubility", 1.0, "mg/mL", "ESOL", "predicted"))
        properties.add(PropertyRecord("solubility", 4.0, "mg/mL", "PubChem", "experimental"))
        assert properties.value("solubility") == 4.0

    def test_order_of_addition_does_not_matter(self):
        properties = PropertySet()
        properties.add(PropertyRecord("logp", 2.0, "", "PubChem", "experimental"))
        properties.add(PropertyRecord("logp", 9.9, "", "RDKit", "estimated"))
        assert properties.value("logp") == 2.0

    def test_user_override_wins_over_experimental(self):
        properties = PropertySet()
        properties.add(PropertyRecord("solubility", 4.0, "mg/mL", "PubChem", "experimental"))
        properties.override("solubility", 0.02, "mg/mL")
        assert properties.value("solubility") == 0.02

    def test_none_values_are_not_stored(self):
        properties = PropertySet()
        properties.add(PropertyRecord("logp", None))
        properties.add(None)
        assert len(properties) == 0

    def test_weakest_identifies_least_reliable(self):
        properties = PropertySet()
        properties.add(PropertyRecord("logp", 2.0, "", "PubChem", "experimental"))
        properties.add(PropertyRecord("solubility", 1.0, "", "ESOL", "predicted"))
        assert properties.weakest(["logp", "solubility"]).name == "solubility"


class TestClassification:
    def _properties(self, solubility, logp=2.0, tpsa=60.0, hbd=1,
                    mw=300.0, method="experimental"):
        properties = PropertySet()
        properties.add(PropertyRecord("solubility", solubility, "mg/mL", "test", method))
        properties.add(PropertyRecord("logp", logp, "", "test", "experimental"))
        properties.add(PropertyRecord("tpsa", tpsa, "A^2", "test", "experimental"))
        properties.add(PropertyRecord("hbd", hbd, "", "test", "experimental"))
        properties.add(PropertyRecord("molecular_weight", mw, "g/mol", "test", "experimental"))
        return properties

    def test_dose_number_formula(self):
        # 100 mg in 250 mL needs 0.4 mg/mL to dissolve, so D0 of exactly 1.
        assert calculators.dose_number(100, 0.4) == pytest.approx(1.0)

    def test_high_solubility_gives_class_one(self):
        result = classify.classify(self._properties(10.0), dose_mg=100)
        assert result.bcs == "I"
        assert result.limiting_factor == "none"

    def test_low_solubility_high_permeability_gives_class_two(self):
        result = classify.classify(self._properties(0.001), dose_mg=200)
        assert result.bcs == "II"

    def test_low_permeability_gives_class_three_or_four(self):
        properties = self._properties(10.0, logp=-1.0, tpsa=180.0, hbd=8, mw=600.0)
        result = classify.classify(properties, dose_mg=100)
        assert result.bcs in ("III", "IV")

    def test_dcs_splits_class_two(self):
        # Dissolvable in 500 mL exceeds the dose, so rate limited: IIa.
        rate_limited = classify.classify(self._properties(0.5), dose_mg=200)
        assert rate_limited.bcs == "II" and rate_limited.dcs == "IIa"
        # Far below the dose, so solubility limited: IIb.
        sol_limited = classify.classify(self._properties(0.0005), dose_mg=200)
        assert sol_limited.bcs == "II" and sol_limited.dcs == "IIb"

    def test_missing_solubility_is_a_caveat_not_a_guess(self):
        properties = PropertySet()
        properties.add(PropertyRecord("logp", 2.0, "", "test", "experimental"))
        result = classify.classify(properties, dose_mg=100)
        assert result.bcs == "unknown"
        assert any("solubility" in c.lower() for c in result.caveats)

    def test_bddcs_not_guessed_without_metabolism(self):
        result = classify.classify(self._properties(10.0), dose_mg=100)
        assert result.bddcs == "unknown"
        result = classify.classify(self._properties(10.0), dose_mg=100,
                                   metabolism="extensive")
        assert result.bddcs == "1"

    def test_borderline_prediction_raises_a_warning(self):
        # D0 near 1 from a predicted solubility must warn.
        properties = self._properties(0.4, method="predicted")
        result = classify.classify(properties, dose_mg=100)
        assert any("boundary" in c for c in result.caveats)

    def test_brick_dust_and_grease_ball_distinguished(self):
        brick = self._properties(0.0005, logp=2.0)
        brick.add(PropertyRecord("melting_point", 250.0, "C", "test", "experimental"))
        assert classify.classify(brick, dose_mg=200).failure_mode == "brick dust"

        grease = self._properties(0.0005, logp=6.0)
        grease.add(PropertyRecord("melting_point", 90.0, "C", "test", "experimental"))
        assert classify.classify(grease, dose_mg=200).failure_mode == "grease ball"

    def test_zero_and_negative_solubility_do_not_crash(self):
        for value in (0.0, -1.0):
            result = classify.classify(self._properties(value), dose_mg=100)
            assert result.bcs == "unknown"


class TestCalculators:
    def test_f2_identical_profiles_is_one_hundred(self):
        profile = [20, 45, 70, 85]
        result = calculators.f2_similarity(profile, profile)
        assert result["f2"] == pytest.approx(100.0)
        assert result["verdict"] == "similar"

    def test_f2_rejects_mismatched_lengths(self):
        assert calculators.f2_similarity([10, 20], [10, 20, 30])["f2"] is None

    def test_f2_warns_on_multiple_points_above_85(self):
        result = calculators.f2_similarity([90, 95, 99], [88, 94, 98])
        assert result["warnings"]

    def test_f2_rejects_out_of_range(self):
        assert calculators.f2_similarity([10, 20, 500], [10, 20, 30])["f2"] is None

    def test_f1_zero_for_identical(self):
        assert calculators.f1_difference([20, 50, 80], [20, 50, 80]) == 0.0

    def test_carr_index_bands(self):
        assert calculators.carr_index(0.50, 0.52)["flow"] == "excellent"
        assert calculators.carr_index(0.30, 0.50)["flow"] in ("very poor",
                                                              "very very poor")

    def test_carr_rejects_tapped_below_bulk(self):
        assert calculators.carr_index(0.60, 0.50)["carr"] is None

    def test_angle_of_repose(self):
        assert calculators.angle_of_repose(1.0, 1.0) == pytest.approx(45.0)
        assert calculators.angle_of_repose(0, 1) is None

    def test_dissolution_efficiency_bounds(self):
        de = calculators.dissolution_efficiency([0, 30, 60], [0, 50, 100])
        assert de is not None and 0 <= de <= 100

    def test_dissolution_efficiency_rejects_unsorted_times(self):
        assert calculators.dissolution_efficiency([0, 60, 30], [0, 50, 100]) is None

    def test_release_model_fitting_ranks_by_aic(self):
        times = [5, 10, 20, 30, 45, 60]
        zero_order = [8, 16, 32, 48, 72, 96]
        fits = calculators.fit_release_models(times, zero_order)
        assert fits, "expected at least one fit"
        assert fits[0].model == "Zero order"

    def test_release_fitting_needs_enough_points(self):
        assert calculators.fit_release_models([1, 2], [10, 20]) == []

    def test_ostwald_freundlich_raises_solubility(self):
        bulk = 0.01
        nano = calculators.ostwald_freundlich(bulk, radius_nm=50)
        assert nano is not None and nano > bulk

    def test_mad_requires_positive_inputs(self):
        assert calculators.maximum_absorbable_dose(0, 1e-4) is None

    def test_scale_batch(self):
        scaled = calculators.scale_batch({"drug": 10.0, "lactose": 90.0}, 1000, 5000)
        assert scaled == {"drug": 50.0, "lactose": 450.0}


class TestResolver:
    def test_detects_identifier_types(self):
        assert resolver.detect_kind("BSYNRYMUTXBXSQ-UHFFFAOYSA-N") == "inchikey"
        assert resolver.detect_kind("50-78-2") == "cas"
        assert resolver.detect_kind("CC(=O)Oc1ccccc1C(=O)O") == "smiles"
        assert resolver.detect_kind("aspirin") == "name"

    def test_salt_split_identifies_counterion(self):
        parent, counterion = resolver.split_salt("CCN.Cl")
        assert parent == "CCN" and counterion == "hydrochloride"

    def test_salt_split_passes_through_neutral(self):
        parent, counterion = resolver.split_salt("CCO")
        assert parent == "CCO" and counterion == ""

    def test_salt_split_handles_duplicate_fragments(self):
        parent, counterion = resolver.split_salt("CCO.CCO")
        assert parent == "CCO"


class TestExcipients:
    def test_hansen_distance_zero_for_identical(self):
        assert excipients.hansen_distance((18, 8, 10), (18, 8, 10)) == 0.0

    def test_hansen_distance_weights_dispersive_term(self):
        d1 = excipients.hansen_distance((18, 8, 10), (20, 8, 10))
        d2 = excipients.hansen_distance((18, 8, 10), (18, 10, 10))
        assert d1 > d2       # the factor of four on the dispersive term

    def test_gordon_taylor_between_the_two_tgs(self):
        blend = excipients.gordon_taylor(50.0, 150.0, 0.3)
        assert blend is not None and 50 < blend < 150

    def test_gordon_taylor_rejects_bad_fraction(self):
        assert excipients.gordon_taylor(50, 150, 1.5) is None

    def test_required_hlb_falls_with_lipophilicity(self):
        assert excipients.required_hlb(1.0) > excipients.required_hlb(6.0)

    def test_surfactant_blend_sums_to_one(self):
        blend = excipients.surfactant_blend(12.0, 15.0, 4.3)
        assert blend is not None
        assert blend[0] + blend[1] == pytest.approx(1.0)

    def test_surfactant_blend_rejects_unreachable_target(self):
        assert excipients.surfactant_blend(20.0, 15.0, 4.3) is None

    def test_polymer_data_loads_and_is_numeric(self):
        rows = excipients.polymers()
        assert len(rows) >= 10
        for row in rows:
            assert 10 < float(row["dd"]) < 25
            assert -50 < float(row["tg_c"]) < 250

    def test_salt_rule_uses_delta_pka(self):
        assert excipients.salt_or_cocrystal(None, 9.0)["verdict"] == "salt"
        assert excipients.salt_or_cocrystal(None, None)["verdict"] == "cocrystal"


class TestEvidence:
    def test_query_strips_operators(self):
        query = evidence.build_query('itra"conazole', "HPMCAS AND *", None)
        assert '"' not in query.replace('"itra conazole"', "").replace(
            '"HPMCAS AND"', "")
        assert "*" not in query

    def test_empty_query_returns_empty(self):
        assert evidence.build_query(None, None, None) == ""
        assert evidence.search(None, None, None) == []

    def test_paper_url_prefers_doi(self):
        paper = evidence.Paper("t", "j", "2020", "10.1/x", "123", True, 0, 0.0)
        assert paper.url == "https://doi.org/10.1/x"
        paper_no_doi = evidence.Paper("t", "j", "2020", "", "123", True, 0, 0.0)
        assert "123" in paper_no_doi.url


class TestReferences:
    def _paper(self, **kwargs):
        from core import evidence
        defaults = dict(
            title="Amorphous solid dispersions of itraconazole with HPMCAS",
            journal="Int J Pharm", year="2019",
            doi="10.1016/j.ijpharm.2019.01001", pmid="30654321",
            is_open_access=True, citations=42, score=0.0,
            authors="Smith J, Patel R, Garcia M", pmcid="PMC6543210")
        defaults.update(kwargs)
        return evidence.Paper(**defaults)

    def test_vancouver_includes_doi_and_number(self):
        from core import references
        line = references.vancouver(self._paper(), 3)
        assert line.startswith("3. Smith J")
        assert "Int J Pharm" in line and "2019" in line
        assert "doi:10.1016/j.ijpharm.2019.01001" in line

    def test_vancouver_falls_back_to_pmid(self):
        from core import references
        line = references.vancouver(self._paper(doi=""), 1)
        assert "PMID:30654321" in line and "doi:" not in line

    def test_apa_shape(self):
        from core import references
        line = references.apa(self._paper())
        assert line.startswith("Smith J et al. (2019).")
        assert "https://doi.org/" in line

    def test_bibtex_key_is_sanitised(self):
        from core import references
        entry = references.bibtex(self._paper(), "we ird/key!")
        assert entry.startswith("@article{weirdkey,")
        assert "doi = {10.1016/j.ijpharm.2019.01001}" in entry

    def test_ris_has_required_tags(self):
        from core import references
        entry = references.ris(self._paper())
        assert entry.startswith("TY  - JOUR") and entry.endswith("ER  - ")
        assert entry.count("AU  - ") == 3

    def test_bibliography_deduplicates_and_numbers(self):
        from core import references
        duplicate = self._paper()
        other = self._paper(doi="10.1021/other", title="Another study")
        sets = [references.ReferenceSet("a", [duplicate, other]),
                references.ReferenceSet("b", [duplicate])]
        numbered = references.numbered_bibliography(sets)
        assert [n for n, _ in numbered] == [1, 2]

    def test_papers_without_identifiers_are_dropped(self):
        from core import references
        anonymous = self._paper(doi="", pmid="")
        numbered = references.numbered_bibliography(
            [references.ReferenceSet("a", [anonymous])])
        assert numbered == []

    def test_export_formats_all_produce_output(self):
        from core import references
        sets = [references.ReferenceSet("a", [self._paper()])]
        for style in ("vancouver", "apa", "bibtex", "ris"):
            assert references.export(sets, style).strip()
        assert references.export([], "vancouver") == ""

    def test_fulltext_link_only_when_available(self):
        assert self._paper().fulltext_url.endswith("PMC6543210")
        assert self._paper(pmcid="", is_open_access=False).fulltext_url == ""

    def test_every_strategy_has_search_terms(self):
        from core import references, strategy
        rule_ids = {r["id"] for r in strategy.load_rules()}
        missing = rule_ids - set(references.STRATEGY_TERMS)
        assert not missing, f"strategies without reference terms: {missing}"
