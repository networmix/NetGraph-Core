# Checking the round-robin proofs

Lean 4 checks how [round robin](../docs/formal/theorems/round-robin.md)
distributes whole units and continues across calls. These theorems describe
the mathematical rule. A separate comparison checks the C++ implementation
on selected inputs. Installing or using NetGraph-Core requires no Lean tools.

## Prerequisites

Install [Elan](https://lean-lang.org/install/), Git and Python 3.11 or later.
Elan reads `lean-toolchain`. Lake fetches mathlib and its pinned dependencies.
Keep the pins unchanged. Downloading the mathlib cache saves compilation time.
The source audit uses only the Python standard library.

## Checking the proofs from the source archive

Run from the root of the extracted archive. All proof inputs are included.
The commands put the report in `build/proofs/check.json`.

```bash
(
    set -e
    cd proofs
    lake exe cache get
    lake --wfail build
    mkdir -p ../build/proofs
    lake exe proof-audit --output "$PWD/../build/proofs/check.json"
    python3 -I -B Checks/audit.py --verify-report "$PWD/../build/proofs/check.json"
    lake env leanchecker --fresh Checks
)
```

The build treats warnings as errors. The source checks reject unfinished
proofs, unsafe code, `native_decide` and kernel bypasses in the model and
examples. The audit accepts only the transitive axioms `propext`,
`Classical.choice` and `Quot.sound`. It checks the executable examples against
`cases.json`. The Python verifier rejects incomplete reports. Finally
`leanchecker` rechecks declarations with Lean's kernel in a fresh environment.

## Checking in a Git checkout

From the repository root, fetch the cache once with `(cd proofs && lake exe cache get)`.
Choose the command for the check you need.

| Command | What it checks |
| --- | --- |
| `bash dev/proofs/run.sh check` | Build and audit the model, verify examples and write `build/proofs/check.json`. |
| `PROOFS_DEPENDENCY_ORIGIN=cache+local bash dev/proofs/run.sh replay` | Run `check` and repeat kernel checking in a fresh environment. |
| `bash dev/proofs/run.sh test` | Verify in a disposable copy that the checks reject invalid proofs and incorrect results. |
| `bash dev/proofs/run.sh test --preflight-only` | Run the source, comparison and artifact controls without Lean. |

For replay, set `PROOFS_DEPENDENCY_ORIGIN` to match how mathlib was built.
Use `cache+local` for the downloaded cache plus local builds, `source` for
a source build or `mixed` for both. Set `PROOFS_PYTHON` to an absolute
interpreter path to override `python3`.

## Compare a wheel with the model

Run `check` first. Install the selected wheel in a clean environment. Export
`PROOFS_NATIVE_PYTHON` with the absolute path to its Python interpreter and
`PROOFS_WHEEL` with the absolute path to the wheel. Run `bash dev/proofs/run.sh bridge`.

The bridge verifies the installed package and extension against the wheel.
It compares source order and shares through `ShortestPaths` and `Pinned`,
including cumulative offers above `2^64`. The examples near `2^127` exercise
only the model. Read the result in `build/proofs/bridge.json`.

For changes to theorems, follow `dev/proofs/README.md` in a Git checkout.
