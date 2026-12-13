import json
import shutil
import subprocess
import sys
from pathlib import Path


def test_fixture_selection(tmp_path):
    root = Path(__file__).parent
    for folder in ("p1_amount", "p2_transaction"):
        shutil.copytree(
            root / folder,
            tmp_path / folder,
            ignore=shutil.ignore_patterns("snapshots", "__pycache__"),
        )
    runner = tmp_path / "p2_transaction" / "run_fixtures.py"
    snapshots = runner.parent / "snapshots"
    known = "four_calls_MaxFlow"

    def run(*names):
        return subprocess.run(
            [sys.executable, "-B", runner, *names],
            capture_output=True,
            text=True,
            timeout=30,
        )

    for names in [("unknown_fixture",), (known, "unknown_fixture")]:
        result = run(*names)
        assert result.returncode != 0
        assert "unknown_fixture" in result.stderr
        assert not snapshots.exists()

    result = run(known, known)
    assert result.returncode == 0, result.stderr
    data = json.loads((snapshots / f"{known}.json").read_text())
    assert data["checks"] and data["passed"]
    assert "1/1 fixtures pass" in result.stdout
    assert f"{len(data['checks'])} checks" in result.stdout.splitlines()[-1]
