import fcntl
import hashlib
import json
import os
import shutil
import threading
import time
from contextlib import contextmanager
from pathlib import Path

from .io import atomic, sha256, write_json
from .tng_client import SourceError


@contextmanager
def collection_lock(root):
    root.mkdir(parents=True, exist_ok=True)
    with (root / ".collection.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise RuntimeError("Another collection process is using this root") from None
        yield


class Store:
    def __init__(self, root, client, budget, reserve):
        self.root = Path(root)
        self.client = client
        self.budget = budget
        self.reserve = reserve
        self.transferred = 0
        self._lock = threading.Lock()
        self._file_locks = {}

    def _charge(self, size, expected=False):
        with self._lock:
            if self.transferred + size > self.budget:
                raise SourceError("transfer_budget")
            if shutil.disk_usage(self.root).free - size < self.reserve:
                raise SourceError("disk_reserve")
            if not expected:
                self.transferred += size

    def check_output(self, size):
        with self._lock:
            if shutil.disk_usage(self.root).free - size < self.reserve:
                raise SourceError("disk_reserve")

    def fetch(self, url, relative, validator=lambda _: None, retry_missing=False):
        with self._lock:
            lock = self._file_locks.setdefault(relative, threading.Lock())
        with lock:
            return self._fetch(url, relative, validator, retry_missing)

    def _fetch(self, url, relative, validator, retry_missing):
        path = self.root / relative
        key = hashlib.sha256(str(relative).encode()).hexdigest()
        receipt = self.root / "manifests" / "downloads" / f"{key}.json"
        prior = json.loads(receipt.read_text()) if receipt.exists() else {}
        if prior.get("url") == url:
            if prior.get("status") == "unavailable" and not retry_missing:
                return prior
            if (prior.get("status") == "verified" and path.is_file()
                    and prior["bytes"] == path.stat().st_size
                    and prior["sha256"] == sha256(path)):
                return prior
        record = {"url": url, "path": str(relative), "status": "pending",
                  "bytes": None, "sha256": None, "http": None}

        def consume(response):
            started = time.monotonic()
            encoding = response.headers.get("Content-Encoding", "identity")
            length = response.headers.get("Content-Length") if encoding == "identity" else None
            if length is not None and not length.isdecimal():
                raise SourceError("invalid_content_length")
            expected = int(length) if length else None
            if expected is not None:
                self._charge(expected, expected=True)
            digest = hashlib.sha256()

            def write(temporary):
                with temporary.open("wb") as stream:
                    for chunk in response.iter_content(chunk_size=1024 * 1024):
                        self._charge(len(chunk))
                        stream.write(chunk)
                        digest.update(chunk)
                size = temporary.stat().st_size
                if expected is not None and expected != size:
                    raise SourceError("temporary_transfer")
                try:
                    validator(temporary)
                except (OSError, ValueError, KeyError, TypeError, RuntimeError, IndexError, Warning) as exc:
                    raise SourceError("invalid_payload") from exc
                record.update(bytes=size, sha256=digest.hexdigest(),
                              stream_and_validation_seconds=round(time.monotonic() - started, 3))

            atomic(path, write)

        try:
            self.client.get(url, consume)
            record.update(status="verified", http=200)
        except SourceError as exc:
            record.update(status=exc.status, http=exc.http, bytes=None, sha256=None)
        except OSError:
            record.update(status="local_io_error", bytes=None, sha256=None)
        write_json(receipt, record)
        return record

    @staticmethod
    def require(record):
        if record["status"] != "verified":
            raise SourceError(record["status"], record["http"])

    def json(self, url, relative):
        record = self.fetch(url, relative, lambda path: json.loads(path.read_text()))
        self.require(record)
        return json.loads((self.root / relative).read_text())
