"""Authentication and access-control tests.

The important cases are the negative ones: the app must stay open when no
provider is configured, and must not let the wrong account in when one is.
"""
import pytest

from core import auth


class FakeUser:
    """Stands in for st.user, which has no attributes when auth is off."""

    def __init__(self, **attributes):
        for key, value in attributes.items():
            setattr(self, key, value)


@pytest.fixture
def secrets(monkeypatch):
    store: dict = {}

    def fake_section(name):
        value = store.get(name, {})
        return dict(value) if isinstance(value, dict) else {}

    monkeypatch.setattr(auth, "_secrets_section", fake_section)
    return store


class TestEnabled:
    def test_disabled_with_no_secrets(self, secrets):
        assert auth.is_enabled() is False

    def test_disabled_without_cookie_secret(self, secrets):
        secrets["auth"] = {"redirect_uri": "https://x/oauth2callback"}
        assert auth.is_enabled() is False

    def test_enabled_with_both_keys(self, secrets):
        secrets["auth"] = {"redirect_uri": "https://x/oauth2callback",
                           "cookie_secret": "s"}
        assert auth.is_enabled() is True


class TestCurrentUser:
    def test_no_user_when_auth_is_off(self, secrets, monkeypatch):
        monkeypatch.setattr(auth.st, "user", FakeUser())
        assert auth.current_user() is None

    def test_missing_is_logged_in_attribute_does_not_raise(self, secrets, monkeypatch):
        """st.user has no is_logged_in attribute unless auth is configured."""
        secrets["auth"] = {"redirect_uri": "https://x", "cookie_secret": "s"}
        monkeypatch.setattr(auth.st, "user", FakeUser())
        assert auth._logged_in() is False
        assert auth.current_user() is None

    def test_reads_user_when_logged_in(self, secrets, monkeypatch):
        secrets["auth"] = {"redirect_uri": "https://x", "cookie_secret": "s"}
        monkeypatch.setattr(auth.st, "user", FakeUser(
            is_logged_in=True, email="a@lab.edu", name="A Researcher", sub="123"))
        user = auth.current_user()
        assert user is not None
        assert user.email == "a@lab.edu" and user.label == "A Researcher"


class TestAccessList:
    def _user(self, monkeypatch, email, verified=True):
        monkeypatch.setattr(auth.st, "user", FakeUser(
            is_logged_in=True, email=email, name="", sub="1",
            email_verified=verified))
        return auth.User(email=email)

    def test_open_when_no_list_configured(self, secrets, monkeypatch):
        user = self._user(monkeypatch, "anyone@anywhere.com")
        allowed, _ = auth._allowed(user)
        assert allowed is True

    def test_domain_allowlist_admits_matching_domain(self, secrets, monkeypatch):
        secrets["access"] = {"allowed_domains": ["lab.edu"]}
        user = self._user(monkeypatch, "person@lab.edu")
        assert auth._allowed(user)[0] is True

    def test_domain_allowlist_refuses_other_domain(self, secrets, monkeypatch):
        secrets["access"] = {"allowed_domains": ["lab.edu"]}
        user = self._user(monkeypatch, "person@elsewhere.com")
        assert auth._allowed(user)[0] is False

    def test_suffix_attack_is_refused(self, secrets, monkeypatch):
        """lab.edu.attacker.net must not match an allowlist of lab.edu."""
        secrets["access"] = {"allowed_domains": ["lab.edu"]}
        for email in ("person@lab.edu.attacker.net", "person@notlab.edu",
                      "person@xlab.edu", "lab.edu@attacker.net"):
            user = self._user(monkeypatch, email)
            assert auth._allowed(user)[0] is False, email

    def test_case_and_whitespace_are_normalised(self, secrets, monkeypatch):
        secrets["access"] = {"allowed_domains": ["  LAB.edu "]}
        user = self._user(monkeypatch, "Person@Lab.EDU")
        assert auth._allowed(user)[0] is True

    def test_named_email_allowlist(self, secrets, monkeypatch):
        secrets["access"] = {"allowed_emails": ["guest@other.org"]}
        assert auth._allowed(self._user(monkeypatch, "guest@other.org"))[0] is True
        assert auth._allowed(self._user(monkeypatch, "else@other.org"))[0] is False

    def test_unverified_email_is_refused(self, secrets, monkeypatch):
        """An unverified address can be claimed by someone who does not own it."""
        secrets["access"] = {"allowed_domains": ["lab.edu"]}
        user = self._user(monkeypatch, "person@lab.edu", verified=False)
        allowed, reason = auth._allowed(user)
        assert allowed is False and "verified" in reason

    def test_missing_email_is_refused_when_a_list_exists(self, secrets, monkeypatch):
        secrets["access"] = {"allowed_domains": ["lab.edu"]}
        monkeypatch.setattr(auth.st, "user", FakeUser(is_logged_in=True))
        assert auth._allowed(auth.User(email=""))[0] is False

    def test_string_instead_of_list_is_handled(self, secrets, monkeypatch):
        secrets["access"] = {"allowed_domains": "lab.edu"}
        assert auth._allowed(self._user(monkeypatch, "p@lab.edu"))[0] is True


class TestGateIsNoOpWhenDisabled:
    def test_require_login_returns_none_without_config(self, secrets):
        assert auth.require_login() is None

    def test_render_sidebar_does_nothing_without_config(self, secrets):
        auth.render_sidebar()      # must not raise
