"""Authentication via OpenID Connect, with an optional access allowlist.

Design decision worth stating: this module stores no passwords. Identity is
delegated to an OIDC provider (Google, Microsoft Entra, Auth0, Okta,
institutional single sign-on), so there is no password database to leak,
no reset flow to abuse and no credential handling in this codebase at all.
A shared-password gate would be simpler and materially weaker.

Authentication is optional. With no `[auth]` block in secrets the app runs
open to everyone, which is its default posture. Adding the block turns on
sign-in; adding `[access]` restricts it further to named people or domains.
"""
from __future__ import annotations

from dataclasses import dataclass

import streamlit as st


@dataclass(frozen=True)
class User:
    email: str = ""
    name: str = ""
    subject: str = ""

    @property
    def label(self) -> str:
        return self.name or self.email or "signed in"


def _secrets_section(name: str) -> dict:
    """Read a secrets section without raising when none is configured."""
    try:
        section = st.secrets.get(name)
    except Exception:
        # No secrets file at all is a normal state, not an error.
        return {}
    if isinstance(section, dict):
        return dict(section)
    try:
        return dict(section)
    except (TypeError, ValueError):
        return {}


def is_enabled() -> bool:
    """True when an OIDC provider is configured."""
    auth = _secrets_section("auth")
    return bool(auth.get("redirect_uri") and auth.get("cookie_secret"))


def _logged_in() -> bool:
    """Read st.user.is_logged_in defensively.

    The attribute does not exist at all when authentication is not
    configured, so it cannot be read directly.
    """
    try:
        return bool(getattr(st.user, "is_logged_in", False))
    except Exception:
        return False


def current_user() -> User | None:
    if not is_enabled() or not _logged_in():
        return None
    try:
        return User(
            email=str(getattr(st.user, "email", "") or ""),
            name=str(getattr(st.user, "name", "") or ""),
            subject=str(getattr(st.user, "sub", "") or ""),
        )
    except Exception:
        return None


def _allowed(user: User) -> tuple[bool, str]:
    """Check the user against the optional access allowlist.

    An email the provider has not verified is refused, because an
    unverified address can be claimed by someone who does not own it.
    """
    access = _secrets_section("access")
    domains = access.get("allowed_domains") or []
    emails = access.get("allowed_emails") or []
    if not domains and not emails:
        return True, ""

    email = user.email.strip().lower()
    if not email:
        return False, "Your identity provider did not return an email address."

    try:
        verified = getattr(st.user, "email_verified", None)
    except Exception:
        verified = None
    if verified is False:
        return False, "Your email address is not verified with your provider."

    if isinstance(emails, str):
        emails = [emails]
    if isinstance(domains, str):
        domains = [domains]

    if email in {str(e).strip().lower() for e in emails}:
        return True, ""

    # Compare the domain exactly, never as a suffix: a suffix test would
    # let example.com.attacker.net through.
    domain = email.rsplit("@", 1)[-1] if "@" in email else ""
    if domain and domain in {str(d).strip().lower().lstrip("@") for d in domains}:
        return True, ""

    return False, "This account is not on the access list for this deployment."


def render_sidebar() -> None:
    """Show who is signed in, and a sign-out control."""
    if not is_enabled():
        return
    user = current_user()
    with st.sidebar:
        st.divider()
        if user is None:
            st.caption("Not signed in")
            if st.button("Sign in", width="stretch"):
                st.login()
        else:
            st.caption(f"Signed in as {user.label}")
            if st.button("Sign out", width="stretch"):
                st.logout()


def require_login() -> User | None:
    """Gate a page. Returns the user, or stops the script.

    When authentication is not configured this is a no-op, so the same
    code runs in an open deployment and a restricted one.
    """
    if not is_enabled():
        return None

    if not _logged_in():
        st.title("Sign in")
        st.write(
            "This deployment of BCSForm requires you to sign in. "
            "Your identity provider handles the credentials; this "
            "application never sees your password."
        )
        if st.button("Sign in", type="primary"):
            st.login()
        st.stop()

    user = current_user()
    if user is None:
        st.error("Your session could not be read. Sign out and try again.")
        if st.button("Sign out"):
            st.logout()
        st.stop()

    permitted, reason = _allowed(user)
    if not permitted:
        st.error(reason)
        st.caption(
            "If you believe this is wrong, ask whoever administers this "
            "deployment to add your address to the access list."
        )
        if st.button("Sign out"):
            st.logout()
        st.stop()

    return user
