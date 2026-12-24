"""Run the selected policy fixtures (default: all) and write ``snapshots/<fixture>.json``.

From this directory, run ``python3 run_fixtures.py [fixture ...]``.
An unknown fixture name or a failed expectation gives exit status 1.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import _network  # noqa: F401
from fixtures import FIXTURE_MAP, FIXTURES
from recorder import PSnap

HERE = Path(__file__).resolve().parent


def run_one(fx) -> dict:
    s = PSnap(fx.name, fx.family, fx.description, fx.rules)
    fx.run(s)
    data = s.finish()
    old = [k for k, v in FIXTURE_MAP.items() if v == fx.name]
    data["regenerates"] = old
    return data


def main(argv: list[str]) -> int:
    only = set(argv[1:])
    names = {fx.name for fx in FIXTURES}
    unknown = only - names
    if unknown:
        for name in sorted(unknown):
            print(f"unknown fixture {name!r}", file=sys.stderr)
        return 1
    missing = sorted(v for v in FIXTURE_MAP.values() if v not in names)
    assert not missing, missing

    out = HERE / "snapshots"
    out.mkdir(exist_ok=True)
    ran = failed = steps = checks = 0
    t0 = time.perf_counter()
    for fx in FIXTURES:
        if only and fx.name not in only:
            continue
        data = run_one(fx)
        (out / f"{fx.name}.json").write_text(json.dumps(data, indent=1) + "\n")
        ran += 1
        steps += data["counts"]["steps"]
        checks += data["counts"]["checks"]
        print(
            f"{'ok  ' if data['passed'] else 'FAIL'} {fx.name} ({data['counts']['checks']} checks)"
        )
        for f in data["failures"]:
            print(f"     {f}")
        if not data["passed"]:
            failed += 1
    print(
        f"{ran - failed}/{ran} fixtures pass, {steps} operations, "
        f"{checks} checks, {time.perf_counter() - t0:.1f} s"
    )
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
