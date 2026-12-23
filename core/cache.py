"""SQLite response cache. Every statement is parameterised.

The cache key is a hash of the namespace and the request key, so no user
string is ever interpolated into SQL or into a file path.
"""
from __future__ import annotations

import hashlib
import json
import os
import sqlite3
import tempfile
import threading
import time
from typing import Any

DEFAULT_TTL = 30 * 24 * 3600      # thirty days
MAX_ENTRY_BYTES = 2_000_000

_lock = threading.Lock()
_connection: sqlite3.Connection | None = None


def _db_path() -> str:
    override = os.environ.get("BCSFORM_CACHE")
    if override:
        # Resolve and confirm the parent exists; never create arbitrary dirs.
        path = os.path.abspath(override)
        if os.path.isdir(os.path.dirname(path)):
            return path
    return os.path.join(tempfile.gettempdir(), "bcsform_cache.sqlite")


def _connect() -> sqlite3.Connection:
    global _connection
    if _connection is None:
        _connection = sqlite3.connect(_db_path(), check_same_thread=False)
        _connection.execute(
            "CREATE TABLE IF NOT EXISTS entries ("
            " key TEXT PRIMARY KEY,"
            " payload TEXT NOT NULL,"
            " stored REAL NOT NULL)"
        )
        _connection.commit()
    return _connection


def _hash(namespace: str, key: str) -> str:
    digest = hashlib.sha256()
    digest.update(namespace.encode("utf-8"))
    digest.update(b"\x00")
    digest.update(key.encode("utf-8"))
    return digest.hexdigest()


def get(namespace: str, key: str, ttl: int = DEFAULT_TTL) -> Any | None:
    try:
        with _lock:
            cursor = _connect().execute(
                "SELECT payload, stored FROM entries WHERE key = ?",
                (_hash(namespace, key),),
            )
            row = cursor.fetchone()
        if row is None:
            return None
        payload, stored = row
        if time.time() - stored > ttl:
            return None
        return json.loads(payload)
    except (sqlite3.Error, ValueError):
        return None      # a broken cache must never break a lookup


def put(namespace: str, key: str, value: Any) -> None:
    try:
        payload = json.dumps(value)
    except (TypeError, ValueError):
        return
    if len(payload) > MAX_ENTRY_BYTES:
        return
    try:
        with _lock:
            connection = _connect()
            connection.execute(
                "INSERT OR REPLACE INTO entries (key, payload, stored) VALUES (?, ?, ?)",
                (_hash(namespace, key), payload, time.time()),
            )
            connection.commit()
    except sqlite3.Error:
        return


def clear() -> None:
    try:
        with _lock:
            connection = _connect()
            connection.execute("DELETE FROM entries")
            connection.commit()
    except sqlite3.Error:
        return
