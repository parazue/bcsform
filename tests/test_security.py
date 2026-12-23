"""Security tests. These are the ones that must never regress."""
import pytest

from core import security


class TestInputValidation:
    def test_rejects_control_characters(self):
        with pytest.raises(security.ValidationError):
            security.validate_name("aspirin\n\rX-Injected: yes")

    def test_rejects_html_and_script(self):
        for payload in ("<script>alert(1)</script>", "aspirin<img src=x>",
                        "javascript:alert(1)"):
            with pytest.raises(security.ValidationError):
                security.validate_name(payload)

    def test_rejects_sql_metacharacters(self):
        for payload in ("aspirin'; DROP TABLE entries;--", 'aspirin" OR "1"="1'):
            with pytest.raises(security.ValidationError):
                security.validate_name(payload)

    def test_rejects_overlong_input(self):
        with pytest.raises(security.ValidationError):
            security.validate_name("a" * 500)

    def test_rejects_empty_and_whitespace(self):
        for payload in ("", "   ", "\t"):
            with pytest.raises(security.ValidationError):
                security.validate_name(payload)

    def test_rejects_non_string(self):
        for payload in (None, 42, [], {}):
            with pytest.raises(security.ValidationError):
                security.validate_name(payload)

    def test_accepts_real_drug_names(self):
        for name in ("aspirin", "itraconazole", "amoxicillin trihydrate",
                     "levodopa/carbidopa", "beta-cyclodextrin",
                     "N-acetylcysteine", "vitamin D3 (cholecalciferol)"):
            assert security.validate_name(name) == name

    def test_cas_checksum_enforced(self):
        assert security.validate_cas("50-78-2") == "50-78-2"      # aspirin
        with pytest.raises(security.ValidationError):
            security.validate_cas("50-78-3")                      # bad check digit
        with pytest.raises(security.ValidationError):
            security.validate_cas("not-a-cas")

    def test_inchikey_shape(self):
        assert security.validate_inchikey("bsyniscqvwejuo-uhfffaoysa-n").endswith("-N")
        with pytest.raises(security.ValidationError):
            security.validate_inchikey("TOO-SHORT-X")

    def test_smiles_length_capped(self):
        with pytest.raises(security.ValidationError):
            security.validate_smiles("C" * 700)

    def test_doi_strips_prefix_and_validates(self):
        assert security.validate_doi("https://doi.org/10.1021/ci034243x") == \
            "10.1021/ci034243x"
        with pytest.raises(security.ValidationError):
            security.validate_doi("not a doi")

    def test_positive_number_rejects_nan_and_infinity(self):
        for payload in (float("nan"), float("inf"), float("-inf"), -1, 0, "abc"):
            with pytest.raises(security.ValidationError):
                security.validate_positive(payload, "Dose", 10000)
        assert security.validate_positive("250", "Dose", 10000) == 250.0


class TestSSRF:
    def test_blocks_non_allowlisted_host(self):
        with pytest.raises(security.SecurityError):
            security.assert_host_allowed("https://evil.example.com/data")

    def test_blocks_http(self):
        with pytest.raises(security.SecurityError):
            security.assert_host_allowed("http://pubchem.ncbi.nlm.nih.gov/x")

    def test_blocks_localhost_and_private_ranges(self):
        for url in ("https://127.0.0.1/admin", "https://localhost/x",
                    "https://169.254.169.254/latest/meta-data/",
                    "https://10.0.0.1/", "https://192.168.1.1/"):
            with pytest.raises(security.SecurityError):
                security.assert_host_allowed(url)

    def test_blocks_credential_and_subdomain_tricks(self):
        for url in ("https://pubchem.ncbi.nlm.nih.gov.evil.com/x",
                    "https://evil.com/pubchem.ncbi.nlm.nih.gov",
                    "https://pubchem.ncbi.nlm.nih.gov:8080/x"):
            with pytest.raises(security.SecurityError):
                security.assert_host_allowed(url)

    def test_get_json_returns_error_not_raise_on_blocked_host(self):
        result = security.get_json("https://evil.example.com/x")
        assert result.ok is False
        assert result.data is None
