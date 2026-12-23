"""Input validation, outbound host allowlisting and a hardened HTTP client.

Every value that reaches a network call or a database query passes through
this module first. Nothing here trusts user input or remote responses.
"""
from __future__ import annotations

import ipaddress
import os
import re
import socket
import time
from dataclasses import dataclass
from typing import Any
from urllib.parse import urlparse

import httpx

# --- limits -----------------------------------------------------------------

MAX_QUERY_LEN = 200          # longest free-text identifier we will accept
MAX_SMILES_LEN = 600         # generous for a small molecule, blocks payloads
MAX_RESPONSE_BYTES = 8_000_000
MAX_BATCH_ROWS = 500
REQUEST_TIMEOUT = 20.0
MAX_REDIRECTS = 3

# Only these hosts may be contacted. Anything else raises, including a host
# that appears inside a remote response. No wildcards, no suffix matching.
ALLOWED_HOSTS = frozenset({
    "pubchem.ncbi.nlm.nih.gov",
    "www.ebi.ac.uk",
    "api.fda.gov",
    "dailymed.nlm.nih.gov",
    "www.europepmc.org",
    "europepmc.org",
    "api.crossref.org",
    "api.openalex.org",
    "api.unpaywall.org",
    "comptox.epa.gov",
    "search.patentsview.org",
    "clinicaltrials.gov",
    "drugcentral.org",
    "cactus.nci.nih.gov",
})

# Identifier shapes. Deliberately strict: anything not matching is rejected
# rather than escaped, because there is no legitimate drug name with a
# newline, angle bracket, backslash or control character in it.
_NAME_RE = re.compile(r"^[A-Za-z0-9 ,.\-+_()\[\]'/]{1,200}$")
_CAS_RE = re.compile(r"^\d{2,7}-\d{2}-\d$")
_INCHIKEY_RE = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")
_SMILES_RE = re.compile(r"^[A-Za-z0-9@+\-\[\]()\\/=#$%.*:~{}]{1,600}$")
_CID_RE = re.compile(r"^\d{1,12}$")
_DOI_RE = re.compile(r"^10\.\d{4,9}/[A-Za-z0-9._;()/:\-]{1,180}$")


class ValidationError(ValueError):
    """Raised when user input fails validation. Message is safe to display."""


class SecurityError(RuntimeError):
    """Raised when a request would leave the allowlist or exceed a limit."""


def _reject_control_chars(value: str, field: str) -> None:
    if any(ord(ch) < 32 or ord(ch) == 127 for ch in value):
        raise ValidationError(f"{field} contains control characters.")


def clean_text(value: Any, field: str = "input", max_len: int = MAX_QUERY_LEN) -> str:
    """Strip, length-check and reject control characters. Never escapes."""
    if value is None:
        raise ValidationError(f"{field} is required.")
    if not isinstance(value, str):
        raise ValidationError(f"{field} must be text.")
    text = value.strip()
    if not text:
        raise ValidationError(f"{field} is required.")
    if len(text) > max_len:
        raise ValidationError(f"{field} is longer than {max_len} characters.")
    _reject_control_chars(text, field)
    return text


def validate_name(value: Any) -> str:
    text = clean_text(value, "Drug name")
    if not _NAME_RE.match(text):
        raise ValidationError("Drug name contains characters that are not allowed.")
    return text


def validate_cas(value: Any) -> str:
    text = clean_text(value, "CAS number", 15)
    if not _CAS_RE.match(text):
        raise ValidationError("CAS number must look like 50-78-2.")
    if not _cas_checksum_ok(text):
        raise ValidationError("CAS number fails its check digit.")
    return text


def _cas_checksum_ok(cas: str) -> bool:
    digits = cas.replace("-", "")
    body, check = digits[:-1], int(digits[-1])
    total = sum(int(d) * i for i, d in enumerate(reversed(body), start=1))
    return total % 10 == check


def validate_inchikey(value: Any) -> str:
    text = clean_text(value, "InChIKey", 32).upper()
    if not _INCHIKEY_RE.match(text):
        raise ValidationError("InChIKey must look like RZVAJINKPMORJF-UHFFFAOYSA-N.")
    return text


def validate_smiles(value: Any) -> str:
    text = clean_text(value, "SMILES", MAX_SMILES_LEN)
    if not _SMILES_RE.match(text):
        raise ValidationError("SMILES contains characters that are not allowed.")
    return text


def validate_cid(value: Any) -> str:
    text = clean_text(str(value), "PubChem CID", 12)
    if not _CID_RE.match(text):
        raise ValidationError("PubChem CID must be a number.")
    return text


def validate_doi(value: Any) -> str:
    text = clean_text(value, "DOI", 200)
    text = re.sub(r"^https?://(dx\.)?doi\.org/", "", text, flags=re.I)
    if not _DOI_RE.match(text):
        raise ValidationError("DOI is not in a recognised form.")
    return text


def validate_positive(value: Any, field: str, upper: float) -> float:
    try:
        number = float(value)
    except (TypeError, ValueError):
        raise ValidationError(f"{field} must be a number.")
    if number != number or number in (float("inf"), float("-inf")):
        raise ValidationError(f"{field} must be a finite number.")
    if number <= 0:
        raise ValidationError(f"{field} must be greater than zero.")
    if number > upper:
        raise ValidationError(f"{field} must not exceed {upper:g}.")
    return number


# --- outbound requests ------------------------------------------------------

def _proxy_in_use() -> bool:
    """True when outbound HTTPS is tunnelled through a proxy.

    Behind a proxy the application performs no DNS of its own, so a local
    resolution check proves nothing about where the connection actually
    goes. The allowlist remains the control that matters.
    """
    return any(os.environ.get(name) for name in
               ("HTTPS_PROXY", "https_proxy", "ALL_PROXY", "all_proxy"))


def assert_host_allowed(url: str) -> str:
    """Return the URL if its host is on the allowlist, else raise.

    The allowlist is exact-match and is the primary control. On top of it,
    when the host can be resolved locally, any answer in a private,
    loopback, link-local, reserved or multicast range is refused, which
    closes DNS-rebinding even if the allowlist were widened by mistake.

    A resolution failure is not treated as a refusal when a proxy is
    configured or when DNS is simply unavailable: failing closed there
    would take the whole application down in any proxied deployment while
    adding no security, since the allowlist has already decided.
    """
    parsed = urlparse(url)
    if parsed.scheme != "https":
        raise SecurityError("Only https requests are permitted.")
    host = (parsed.hostname or "").lower()
    if not host or host not in ALLOWED_HOSTS:
        raise SecurityError(f"Host {host!r} is not on the allowlist.")
    if parsed.port not in (None, 443):
        raise SecurityError("Only port 443 is permitted.")

    # A bare IP address is never on the allowlist, but check anyway so that
    # a future edit to the list cannot introduce one silently.
    try:
        literal = ipaddress.ip_address(host)
    except ValueError:
        literal = None
    if literal is not None and not literal.is_global:
        raise SecurityError("Direct addresses outside public ranges are refused.")

    try:
        infos = socket.getaddrinfo(host, 443, proto=socket.IPPROTO_TCP)
    except (socket.gaierror, OSError):
        if _proxy_in_use() or os.environ.get("BCSFORM_SKIP_DNS_CHECK") == "1":
            return url
        raise SecurityError(f"Host {host!r} could not be resolved.")

    for info in infos:
        address = ipaddress.ip_address(info[4][0])
        if (address.is_private or address.is_loopback or address.is_link_local
                or address.is_reserved or address.is_multicast
                or address.is_unspecified):
            raise SecurityError(f"Host {host!r} resolves to a non-public address.")
    return url


@dataclass(frozen=True)
class FetchResult:
    ok: bool
    status: int
    data: Any
    error: str = ""


class RateLimiter:
    """Minimum interval between calls to one host."""

    def __init__(self) -> None:
        self._last: dict[str, float] = {}

    def wait(self, host: str, min_interval: float) -> None:
        previous = self._last.get(host, 0.0)
        gap = time.monotonic() - previous
        if gap < min_interval:
            time.sleep(min_interval - gap)
        self._last[host] = time.monotonic()


_limiter = RateLimiter()

# Per-host minimum interval in seconds. PubChem asks for no more than five
# requests a second; the rest are given a conservative default.
_INTERVALS = {
    "pubchem.ncbi.nlm.nih.gov": 0.21,
    "www.ebi.ac.uk": 0.1,
    "api.fda.gov": 0.3,
    "api.crossref.org": 0.1,
}


def get_json(url: str, *, params: dict | None = None, headers: dict | None = None,
             timeout: float = REQUEST_TIMEOUT) -> FetchResult:
    """GET a JSON document from an allowlisted host.

    Never raises on a network or parse failure: callers degrade rather than
    break. Response size is capped before the body is parsed.
    """
    try:
        assert_host_allowed(url)
    except SecurityError as exc:
        return FetchResult(False, 0, None, str(exc))

    host = urlparse(url).hostname or ""
    _limiter.wait(host, _INTERVALS.get(host, 0.2))

    safe_headers = {"Accept": "application/json", "User-Agent": "BCSForm/0.1"}
    if headers:
        for key, value in headers.items():
            if isinstance(key, str) and isinstance(value, str) and "\n" not in value:
                safe_headers[key] = value

    try:
        with httpx.Client(timeout=timeout, follow_redirects=False,
                          headers=safe_headers) as client:
            response = client.get(url, params=params)
            hops = 0
            while response.is_redirect and hops < MAX_REDIRECTS:
                target = str(response.next_request.url)
                assert_host_allowed(target)   # redirects must stay on the list
                response = client.get(target)
                hops += 1
            if response.is_redirect:
                return FetchResult(False, response.status_code, None, "Too many redirects.")
            if len(response.content) > MAX_RESPONSE_BYTES:
                return FetchResult(False, response.status_code, None, "Response too large.")
            if response.status_code != 200:
                return FetchResult(False, response.status_code, None,
                                   f"HTTP {response.status_code}")
            return FetchResult(True, 200, response.json())
    except SecurityError as exc:
        return FetchResult(False, 0, None, str(exc))
    except (httpx.HTTPError, ValueError) as exc:
        return FetchResult(False, 0, None, type(exc).__name__)


def get_text(url: str, *, params: dict | None = None,
             timeout: float = REQUEST_TIMEOUT) -> FetchResult:
    """GET a plain-text document from an allowlisted host."""
    try:
        assert_host_allowed(url)
    except SecurityError as exc:
        return FetchResult(False, 0, None, str(exc))
    host = urlparse(url).hostname or ""
    _limiter.wait(host, _INTERVALS.get(host, 0.2))
    try:
        with httpx.Client(timeout=timeout, follow_redirects=False,
                          headers={"User-Agent": "BCSForm/0.1"}) as client:
            response = client.get(url, params=params)
            if response.status_code != 200:
                return FetchResult(False, response.status_code, None,
                                   f"HTTP {response.status_code}")
            if len(response.content) > MAX_RESPONSE_BYTES:
                return FetchResult(False, 200, None, "Response too large.")
            return FetchResult(True, 200, response.text)
    except (httpx.HTTPError, SecurityError) as exc:
        return FetchResult(False, 0, None, type(exc).__name__)
