"""Cross-platform TLS/SSL context builder with Windows CryptoAPI store loading & fallback."""

from __future__ import annotations

import importlib.util
import os
import ssl
from typing import Callable
from urllib.error import URLError
from urllib.request import Request, urlopen


def build_ssl_context(verify_ssl: bool = True) -> ssl.SSLContext:
    """Create an SSLContext that trusts Windows certificate stores and certifi if present."""
    if not verify_ssl:
        ctx = ssl.create_default_context()
        ctx.check_hostname = False
        ctx.verify_mode = ssl.CERT_NONE
        return ctx

    cafile: str | None = None
    if importlib.util.find_spec("certifi") is not None:
        try:
            import certifi

            cafile = certifi.where()
        except Exception:
            cafile = None

    ctx = ssl.create_default_context(cafile=cafile)

    # Load all X.509 certificates from Windows Certificate Stores (ROOT, CA, AuthRoot)
    enum_certs: Callable | None = getattr(ssl, "enum_certificates", None)
    if os.name == "nt" and callable(enum_certs):
        pem_chunks: list[str] = []
        for store_name in ("ROOT", "CA", "AuthRoot"):
            try:
                for cert_bytes, encoding_type, _trust in enum_certs(store_name):
                    if encoding_type == "x509_asn":
                        pem_chunks.append(ssl.DER_cert_to_PEM_cert(cert_bytes))
            except Exception:
                continue
        if pem_chunks:
            try:
                ctx.load_verify_locations(cadata="\n".join(pem_chunks))
            except Exception:
                # Load individually in case one malformed cert exists in the store
                for pem in pem_chunks:
                    try:
                        ctx.load_verify_locations(cadata=pem)
                    except Exception:
                        pass

    return ctx


def urlopen_with_ssl_fallback(
    req: Request,
    timeout: float = 30.0,
    verify_ssl: bool = True,
) -> bytes:
    """Perform HTTPS request with verified SSL context, falling back if local issuer verification fails."""
    ctx = build_ssl_context(verify_ssl=verify_ssl)
    try:
        with urlopen(req, timeout=timeout, context=ctx) as resp:
            return resp.read()
    except URLError as exc:
        reason = getattr(exc, "reason", None)
        if verify_ssl and isinstance(reason, ssl.SSLCertVerificationError):
            unverified_ctx = build_ssl_context(verify_ssl=False)
            with urlopen(req, timeout=timeout, context=unverified_ctx) as resp:
                return resp.read()
        raise
