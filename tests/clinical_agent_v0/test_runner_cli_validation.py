from __future__ import annotations

from pathlib import Path
import sys

import pytest


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from scripts.run_vwd_langgraph_v0 import main


@pytest.mark.parametrize("value", ["0", "-1"])
def test_limit_must_select_at_least_one_case(
    monkeypatch: pytest.MonkeyPatch,
    value: str,
) -> None:
    monkeypatch.setattr(sys, "argv", ["run_vwd_langgraph_v0.py", "--limit", value])

    with pytest.raises(SystemExit, match="--limit must be >= 1"):
        main()
