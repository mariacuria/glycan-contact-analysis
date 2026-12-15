# scripts/utils/http_helpers.py
"""
HTTP utilities: session factory, remote-size probe, and byte formatter.
"""

from __future__ import annotations

import logging

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

logger = logging.getLogger(__name__)

# ── Constants ──────────────────────────────────────────────────────────────────

RETRY_TOTAL = 5
RETRY_BACKOFF_FACTOR = 10           # seconds (urllib3 uses exponential backoff)
RETRY_STATUS_CODES = (429, 500, 502, 503, 504)
CONNECT_TIMEOUT = 30                # seconds
READ_TIMEOUT = 3600                 # seconds (1 hour)

# ── Helpers ────────────────────────────────────────────────────────────────────


def format_bytes(n: int) -> str:
    """Return a human-readable string for a byte count (e.g. ``"1.4 MB"``)."""
    for unit, threshold in (("GB", 1 << 30), ("MB", 1 << 20), ("KB", 1 << 10)):
        if n >= threshold:
            return f"{n / threshold:.1f} {unit}"
    return f"{n} B"


def build_session() -> requests.Session:
    """Return a ``requests.Session`` pre-configured with retry logic."""
    retry = Retry(
        total=RETRY_TOTAL,
        backoff_factor=RETRY_BACKOFF_FACTOR,
        status_forcelist=RETRY_STATUS_CODES,
        allowed_methods=["HEAD", "GET"],
        raise_on_status=False,
    )
    adapter = HTTPAdapter(max_retries=retry)
    session = requests.Session()
    session.mount("https://", adapter)
    session.mount("http://", adapter)
    return session


def get_json(session: requests.Session, url: str, params: dict | None = None) -> dict | None:
    """
    GET url and return parsed JSON, or None on any HTTP / network error.
    Caller decides what an empty result means.
    """
    try:
        r = session.get(url, params=params, timeout=(CONNECT_TIMEOUT, READ_TIMEOUT))
        r.raise_for_status()
        return r.json()
    except requests.RequestException:
        logger.exception("GET failed: %s", url)
        return None


def get_remote_size(session: requests.Session, url: str) -> int | None:
    """
    Issue a HEAD request and return the ``Content-Length`` in bytes.

    Returns ``None`` if the server does not advertise a size or the request fails.
    """
    try:
        resp = session.head(
            url,
            timeout=(CONNECT_TIMEOUT, READ_TIMEOUT),
            allow_redirects=True,
        )
        resp.raise_for_status()
        raw = resp.headers.get("Content-Length", "").strip()
        return int(raw) if raw.isdigit() else None
    except requests.RequestException:
        logger.exception("HEAD request failed for %s", url)
        return None