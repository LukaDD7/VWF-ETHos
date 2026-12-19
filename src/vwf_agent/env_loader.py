"""Small stdlib-only ``.env`` reader that preserves the caller's environment."""

from __future__ import annotations

import os
import re
import urllib.parse
from pathlib import Path

_ENV_NAME_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")


def load_dotenv_if_present(env_path: Path | None = None) -> list[str]:
    """Load ``KEY=VALUE`` entries without replacing shell-provided values.

    When ``env_path`` is omitted, ``.env`` in the current working directory is
    considered. Only successfully loaded key names are returned. Values are
    never included in the return value or printed.
    """
    path = env_path if env_path is not None else Path(".env")
    if not path.is_file():
        return []

    loaded: list[str] = []
    for raw_line in path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("export "):
            line = line[len("export "):].lstrip()
        if "=" not in line:
            continue

        key, value = line.split("=", 1)
        key = key.strip()
        if not _ENV_NAME_RE.fullmatch(key) or key in os.environ:
            continue

        value = value.strip()
        if len(value) >= 2 and value[0] == value[-1] and value[0] in {"'", '"'}:
            value = value[1:-1]
        os.environ[key] = value
        loaded.append(key)

    return loaded


def redact_secret_values(message: str) -> str:
    """Redact configured API-key values and URL query parameters from errors."""
    secret_names = {
        "NCBI_API_KEY",
        "PUBMED_API_KEY",
        "BOYU_API_KEY",
        "OPENAI_API_KEY",
        os.environ.get("VWF_LLM_API_KEY_ENV", "BOYU_API_KEY"),
    }
    redacted = message
    for name in secret_names:
        value = os.environ.get(name)
        if value:
            for candidate in {value, urllib.parse.quote(value, safe="")}:
                redacted = redacted.replace(candidate, "[REDACTED]")
    return re.sub(
        r"([?&](?:api_key|apikey)=)[^&\s]+",
        r"\1[REDACTED]",
        redacted,
        flags=re.IGNORECASE,
    )
