import os
import threading
import time
from datetime import datetime, timezone
from email.utils import parsedate_to_datetime
from urllib.parse import parse_qs, urljoin, urlsplit, urlunsplit

import requests

ORIGIN = "https://www.tng-project.org"
SIMULATIONS = {"TNG50-1": 1e9, "TNG100-1": 1e10}


class SourceError(RuntimeError):
    def __init__(self, status, http=None):
        self.status = status
        self.http = http
        super().__init__(status if http is None else f"{status} (HTTP {http})")


def official_url(link, base=ORIGIN, allow_http_upgrade=True):
    target = urlsplit(urljoin(base, link))
    if ((target.scheme != "https" and not (allow_http_upgrade and target.scheme == "http"))
            or target.netloc != "www.tng-project.org"
            or not target.path.startswith("/api/")
            or target.fragment or "api_key" in target.query.lower()):
        raise SourceError("untrusted_source_url")
    return urlunsplit(("https", target.netloc, target.path, target.query, ""))


def redirect_url(link, base):
    target = urlsplit(urljoin(base, link))
    if (target.scheme == "https" and target.netloc == "data-eu.tng-project.org"
            and target.path.startswith(("/file/", "/tree/", "/info/")) and not target.fragment
            and set(parse_qs(target.query)) == {"token"}):
        return target.geturl(), False
    return official_url(link, base, False), True


def snapshot_url(sim, snapshot):
    if sim not in SIMULATIONS or not 0 <= snapshot <= 99:
        raise ValueError("Unsupported simulation or snapshot")
    return f"{ORIGIN}/api/{sim}/snapshots/{snapshot}/"


def subhalo_url(sim, snapshot, subfind):
    if subfind < 0:
        raise ValueError("Negative Subfind ID")
    return snapshot_url(sim, snapshot) + f"subhalos/{subfind}/"


def image_url(sim, snapshot, subfind, product, view):
    if product not in {"idealized", "realistic"} or view not in {"v0", "v1", "v2", "v3"}:
        raise ValueError("Unsupported image product or camera")
    return subhalo_url(sim, snapshot, subfind) + f"skirt/skirt_images_hsc_{product}_{view}.fits"


class TNGClient:
    def __init__(self, interval=1.0, attempts=4, timeout=(10, 90)):
        self._key = os.getenv("TNG_API_KEY")
        if not self._key:
            raise SourceError("missing_api_key")
        self.interval = interval
        self.attempts = attempts
        self.timeout = timeout
        self._lock = threading.Lock()
        self._local = threading.local()
        self._next = {True: 0.0, False: 0.0}

    def _pace(self, api):
        while True:
            with self._lock:
                now = time.monotonic()
                remaining = self._next[api] - now
                if remaining <= 0:
                    self._next[api] = now + self.interval
                    return
            time.sleep(remaining)

    def _session(self, api=True):
        attr = "session" if api else "download_session"
        if not hasattr(self._local, attr):
            setattr(self._local, attr, requests.Session())
        return getattr(self._local, attr)

    def _pause(self, attempt, retry_after, api):
        delay = 2 ** attempt
        if retry_after:
            try:
                delay = max(delay, int(retry_after))
            except ValueError:
                try:
                    date = parsedate_to_datetime(retry_after)
                    delay = max(delay, (date - datetime.now(timezone.utc)).total_seconds())
                except (TypeError, ValueError, OverflowError):
                    pass
        with self._lock:
            self._next[api] = max(self._next[api], time.monotonic() + delay)
        if delay > 60:
            raise SourceError("server_cooldown")

    def get(self, url, consume):
        for attempt in range(self.attempts):
            retry_after = None
            target, api = official_url(url), True
            try:
                for _ in range(6):
                    self._pace(api)
                    headers = {"Accept-Encoding": "identity", "Accept": "application/json, application/octet-stream, */*"}
                    if api:
                        headers["api-key"] = self._key
                    with self._session(api).get(target, headers=headers, stream=True,
                                             allow_redirects=False, timeout=self.timeout) as response:
                        status = response.status_code
                        if status in {301, 302, 303, 307, 308} and "Location" in response.headers:
                            target, api = redirect_url(response.headers["Location"], target)
                            continue
                        if status == 200:
                            return consume(response)
                        if status in {401, 403}:
                            raise SourceError("authentication_or_permission", status)
                        if status in {404, 410}:
                            raise SourceError("unavailable", status)
                        if status in {408, 425, 429} or 500 <= status < 600:
                            retry_after = response.headers.get("Retry-After")
                            error = SourceError("temporary_http", status)
                            break
                        raise SourceError("unexpected_http", status)
                else:
                    raise SourceError("redirect_loop")
            except requests.RequestException:
                error = SourceError("temporary_network")
            except SourceError as exc:
                if exc.status != "temporary_transfer":
                    raise
                error = exc
            if attempt + 1 == self.attempts:
                if retry_after:
                    self._pause(attempt, retry_after, api)
                raise error
            self._pause(attempt, retry_after, api)
