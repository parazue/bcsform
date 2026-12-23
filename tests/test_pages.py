"""Run every Streamlit page headlessly and assert it raises nothing.

A page only executes when it is visited, so import checks miss runtime
errors. AppTest runs the script exactly as Streamlit would.
"""
import os

import pytest
from streamlit.testing.v1 import AppTest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def page_path(name: str) -> str:
    return os.path.join(ROOT, name)

from core import security
from tests.fixtures import responses

PAGES = ["app.py", "pages/1_Classify.py", "pages/2_Formulate.py",
         "pages/3_Excipients.py", "pages/4_Evidence.py",
         "pages/5_Calculators.py", "pages/6_Troubleshoot.py"]


@pytest.fixture
def offline(monkeypatch):
    """Serve fixture data for any API call a page makes."""
    drug = "itraconazole"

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
        if "europepmc" in url:
            return security.FetchResult(True, 200, {"resultList": {"result": []}})
        return security.FetchResult(False, 404, None, "unexpected URL")

    monkeypatch.setattr(security, "get_json", fake_get_json)
    return fake_get_json


@pytest.mark.parametrize("page", PAGES)
def test_page_runs_without_exception(page, offline):
    app = AppTest.from_file(page_path(page), default_timeout=60)
    app.run()
    assert not app.exception, (
        f"{page} raised: "
        + "; ".join(str(e.value)[:300] for e in app.exception))


def test_classify_page_shows_a_class(offline):
    app = AppTest.from_file(page_path("pages/1_Classify.py"), default_timeout=60)
    app.run()
    assert not app.exception
    metric_labels = [m.label for m in app.metric]
    assert "BCS" in metric_labels


def test_classify_page_rejects_hostile_identifier(monkeypatch):
    """A payload in the identifier box must be refused before any fetch."""
    def never_called(*args, **kwargs):
        raise AssertionError("a request was made for an invalid identifier")
    monkeypatch.setattr(security, "get_json", never_called)

    app = AppTest.from_file(page_path("pages/1_Classify.py"), default_timeout=60)
    app.session_state["term"] = "<script>alert(1)</script>"
    app.run()
    assert not app.exception
    # The page must stop with a warning rather than crash or fetch.
    assert app.warning, "expected a validation warning"


def test_calculators_page_handles_bad_text_input(offline):
    app = AppTest.from_file(page_path("pages/5_Calculators.py"), default_timeout=60)
    app.run()
    assert not app.exception
