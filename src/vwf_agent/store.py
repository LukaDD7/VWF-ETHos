"""Lightweight SQLite checkpoint & provenance store for deterministic resumability."""

from __future__ import annotations

import hashlib
import json
import sqlite3
from contextlib import closing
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

    SHARED_CACHE_SOURCES = {
        "clinvar_esearch",
        "clinvar_vcv_xml",
        "gnomad_v4_var",
        "gnomad_v4_cov",
        "epmc_fulltext_xml",
        "ncbi_esearch",
        "ncbi_esummary",
        "europe_pmc",
        "europe_pmc_pmid",
        "ncbi_pmc_fulltext_xml",
        "pubmed_abstract_xml",
    }

    def __init__(self, db_path: Path, *, shared_cache_path: Path | None = None) -> None:
        self.db_path = db_path
        self.shared_cache_path = (
            shared_cache_path if shared_cache_path and shared_cache_path.resolve() != db_path.resolve() else None
        )
        self.shared_cache_hits = 0
        self.db_path.parent.mkdir(parents=True, exist_ok=True)
        self._init_db()
        if self.shared_cache_path is not None:
            self.shared_cache_path.parent.mkdir(parents=True, exist_ok=True)
            self._init_cache_db(self.shared_cache_path)

    def _connect(self) -> sqlite3.Connection:
        return sqlite3.connect(str(self.db_path))

    def _init_db(self) -> None:
        with closing(self._connect()) as conn, conn:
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

    @staticmethod
    def _init_cache_db(path: Path) -> None:
        with closing(sqlite3.connect(str(path))) as conn, conn:
            conn.execute(
                """
                CREATE TABLE IF NOT EXISTS api_cache (
                    cache_key TEXT PRIMARY KEY,
                    source TEXT NOT NULL,
                    response_json TEXT NOT NULL,
                    fetched_at_iso TEXT NOT NULL
                )
                """
            )

    def save_checkpoint(self, run_id: str, stage_name: str, status: str, payload: Any) -> None:
        encoded = json.dumps(payload, ensure_ascii=False, sort_keys=True)
        with closing(self._connect()) as conn, conn:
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
        with closing(self._connect()) as conn:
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
        with closing(self._connect()) as conn, conn:
            conn.execute(
                """
                INSERT OR REPLACE INTO call_receipts (call_key, run_id, receipt_json, created_at_iso)
                VALUES (?, ?, ?, ?)
                """,
                (call_key, run_id, json.dumps(receipt, ensure_ascii=False), utc_now_iso()),
            )

    def list_receipts(self, run_id: str) -> list[dict[str, Any]]:
        with closing(self._connect()) as conn:
            rows = conn.execute(
                "SELECT receipt_json FROM call_receipts WHERE run_id=? ORDER BY created_at_iso",
                (run_id,),
            ).fetchall()
        return [json.loads(r[0]) for r in rows]

    def cache_get(self, cache_key: str) -> dict[str, Any] | None:
        with closing(self._connect()) as conn:
            row = conn.execute(
                "SELECT response_json FROM api_cache WHERE cache_key=?",
                (cache_key,),
            ).fetchone()
        if row:
            return json.loads(row[0])
        if self.shared_cache_path is None:
            return None

        with closing(sqlite3.connect(str(self.shared_cache_path))) as conn:
            row = conn.execute(
                "SELECT source, response_json FROM api_cache WHERE cache_key=?",
                (cache_key,),
            ).fetchone()
        if not row:
            return None

        source, response_json = row
        response = json.loads(response_json)
        self.shared_cache_hits += 1
        self.cache_put(cache_key, source, response)
        return response

    def cache_put(self, cache_key: str, source: str, response: dict[str, Any]) -> None:
        encoded = json.dumps(response, ensure_ascii=False)
        fetched_at = utc_now_iso()
        with closing(self._connect()) as conn, conn:
            conn.execute(
                """
                INSERT OR REPLACE INTO api_cache (cache_key, source, response_json, fetched_at_iso)
                VALUES (?, ?, ?, ?)
                """,
                (cache_key, source, encoded, fetched_at),
            )
        if self.shared_cache_path is not None and source in self.SHARED_CACHE_SOURCES:
            with closing(sqlite3.connect(str(self.shared_cache_path))) as conn, conn:
                conn.execute(
                    """
                    INSERT INTO api_cache (cache_key, source, response_json, fetched_at_iso)
                    VALUES (?, ?, ?, ?)
                    ON CONFLICT(cache_key) DO UPDATE SET
                        source=excluded.source,
                        response_json=excluded.response_json,
                        fetched_at_iso=excluded.fetched_at_iso
                    WHERE excluded.fetched_at_iso >= api_cache.fetched_at_iso
                    """,
                    (cache_key, source, encoded, fetched_at),
                )

    def import_successful_caches(self, source_db_path: Path) -> int:
        """Import only successful upstream API cache entries into the shared cache."""
        if self.shared_cache_path is None:
            raise ValueError("SHARED_CACHE_PATH_REQUIRED_FOR_BACKFILL")
        if not source_db_path.is_file():
            raise FileNotFoundError(f"Backfill state database does not exist: {source_db_path}")

        with closing(sqlite3.connect(source_db_path.resolve().as_uri() + "?mode=ro", uri=True)) as source_conn:
            rows = source_conn.execute(
                "SELECT cache_key, source, response_json, fetched_at_iso FROM api_cache"
            ).fetchall()

        allowed_rows = [row for row in rows if row[1] in self.SHARED_CACHE_SOURCES]
        with closing(sqlite3.connect(str(self.shared_cache_path))) as shared_conn, shared_conn:
            shared_conn.executemany(
                """
                INSERT INTO api_cache (cache_key, source, response_json, fetched_at_iso)
                VALUES (?, ?, ?, ?)
                ON CONFLICT(cache_key) DO UPDATE SET
                    source=excluded.source,
                    response_json=excluded.response_json,
                    fetched_at_iso=excluded.fetched_at_iso
                WHERE excluded.fetched_at_iso >= api_cache.fetched_at_iso
                """,
                allowed_rows,
            )
        return len(allowed_rows)
