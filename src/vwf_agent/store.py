"""Lightweight SQLite checkpoint & provenance store for deterministic resumability."""

from __future__ import annotations

import hashlib
import json
import sqlite3
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


def utc_now_iso() -> str:
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


class CheckpointStore:
    """SQLite-backed stage checkpoint, API cache, and LLM receipt ledger."""

    def __init__(self, db_path: Path) -> None:
        self.db_path = db_path
        self.db_path.parent.mkdir(parents=True, exist_ok=True)
        self._init_db()

    def _connect(self) -> sqlite3.Connection:
        return sqlite3.connect(str(self.db_path))

    def _init_db(self) -> None:
        with self._connect() as conn:
            conn.executescript(
                """
                CREATE TABLE IF NOT EXISTS stage_checkpoints (
                    run_id TEXT NOT NULL,
                    stage_name TEXT NOT NULL,
                    status TEXT NOT NULL,
                    payload_json TEXT NOT NULL,
                    updated_at_iso TEXT NOT NULL,
                    PRIMARY KEY (run_id, stage_name)
                );
                CREATE TABLE IF NOT EXISTS api_cache (
                    cache_key TEXT PRIMARY KEY,
                    source TEXT NOT NULL,
                    response_json TEXT NOT NULL,
                    fetched_at_iso TEXT NOT NULL
                );
                CREATE TABLE IF NOT EXISTS call_receipts (
                    call_key TEXT PRIMARY KEY,
                    run_id TEXT NOT NULL,
                    receipt_json TEXT NOT NULL,
                    created_at_iso TEXT NOT NULL
                );
                """
            )

    def save_checkpoint(self, run_id: str, stage_name: str, status: str, payload: Any) -> None:
        encoded = json.dumps(payload, ensure_ascii=False, sort_keys=True)
        with self._connect() as conn:
            conn.execute(
                """
                INSERT INTO stage_checkpoints (run_id, stage_name, status, payload_json, updated_at_iso)
                VALUES (?, ?, ?, ?, ?)
                ON CONFLICT(run_id, stage_name) DO UPDATE SET
                    status=excluded.status,
                    payload_json=excluded.payload_json,
                    updated_at_iso=excluded.updated_at_iso
                """,
                (run_id, stage_name, status, encoded, utc_now_iso()),
            )

    def load_checkpoint(self, run_id: str, stage_name: str) -> dict[str, Any] | None:
        with self._connect() as conn:
            row = conn.execute(
                "SELECT status, payload_json, updated_at_iso FROM stage_checkpoints WHERE run_id=? AND stage_name=?",
                (run_id, stage_name),
            ).fetchone()
        if not row:
            return None
        return {
            "status": row[0],
            "payload": json.loads(row[1]),
            "updated_at_iso": row[2],
        }

    def save_receipt(self, run_id: str, call_key: str, receipt: dict[str, Any]) -> None:
        with self._connect() as conn:
            conn.execute(
                """
                INSERT OR REPLACE INTO call_receipts (call_key, run_id, receipt_json, created_at_iso)
                VALUES (?, ?, ?, ?)
                """,
                (call_key, run_id, json.dumps(receipt, ensure_ascii=False), utc_now_iso()),
            )

    def list_receipts(self, run_id: str) -> list[dict[str, Any]]:
        with self._connect() as conn:
            rows = conn.execute(
                "SELECT receipt_json FROM call_receipts WHERE run_id=? ORDER BY created_at_iso",
                (run_id,),
            ).fetchall()
        return [json.loads(r[0]) for r in rows]

    def cache_get(self, cache_key: str) -> dict[str, Any] | None:
        with self._connect() as conn:
            row = conn.execute(
                "SELECT response_json FROM api_cache WHERE cache_key=?",
                (cache_key,),
            ).fetchone()
        return json.loads(row[0]) if row else None

    def cache_put(self, cache_key: str, source: str, response: dict[str, Any]) -> None:
        with self._connect() as conn:
            conn.execute(
                """
                INSERT OR REPLACE INTO api_cache (cache_key, source, response_json, fetched_at_iso)
                VALUES (?, ?, ?, ?)
                """,
                (cache_key, source, json.dumps(response, ensure_ascii=False), utc_now_iso()),
            )
