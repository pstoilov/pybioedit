"""Shared HTTP requester factories and ID normalization helpers for remote API tools."""

from __future__ import annotations

import json
from typing import Any, Callable
from urllib.request import Request

from .ssl_context import urlopen_with_ssl_fallback

DEFAULT_USER_AGENT = "PyBioEdit/1.0"

HttpBytesRequester = Callable[[str, float], bytes]
HttpTextRequester = Callable[[str, float], str]
HttpJsonRequester = Callable[[str, float], Any]


def make_bytes_requester(
    verify_ssl: bool = True,
    user_agent: str = DEFAULT_USER_AGENT,
    accept: str | None = None,
) -> HttpBytesRequester:
    """Build a URL-fetching callable that returns raw response bytes."""
    headers = {"User-Agent": user_agent}
    if accept:
        headers["Accept"] = accept

    def _req(url: str, timeout: float) -> bytes:
        req = Request(url, headers=headers)
        return urlopen_with_ssl_fallback(req, timeout=timeout, verify_ssl=verify_ssl)

    return _req


def make_text_requester(
    verify_ssl: bool = True,
    user_agent: str = DEFAULT_USER_AGENT,
    accept: str | None = None,
) -> HttpTextRequester:
    """Build a URL-fetching callable that returns UTF-8 decoded response text."""
    fetch_bytes = make_bytes_requester(
        verify_ssl=verify_ssl,
        user_agent=user_agent,
        accept=accept,
    )

    def _req(url: str, timeout: float) -> str:
        return fetch_bytes(url, timeout).decode("utf-8", errors="replace")

    return _req


def make_json_requester(
    verify_ssl: bool = True,
    user_agent: str = DEFAULT_USER_AGENT,
) -> HttpJsonRequester:
    """Build a URL-fetching callable that requests and parses JSON."""
    fetch_text = make_text_requester(
        verify_ssl=verify_ssl,
        user_agent=user_agent,
        accept="application/json",
    )

    def _req(url: str, timeout: float) -> Any:
        return json.loads(fetch_text(url, timeout))

    return _req


def normalize_id_list(raw_ids: object) -> list[str]:
    """Normalize a comma/semicolon-separated string or sequence of IDs into a deduplicated list."""
    candidates: list[str] = []
    if isinstance(raw_ids, str):
        candidates = [p.strip() for p in raw_ids.replace(";", ",").split(",")]
    elif isinstance(raw_ids, (list, tuple, set)):
        for item in raw_ids:
            if item is not None:
                candidates.append(str(item).strip())
    result: list[str] = []
    seen: set[str] = set()
    for cid in candidates:
        if cid and cid not in seen:
            seen.add(cid)
            result.append(cid)
    return result
