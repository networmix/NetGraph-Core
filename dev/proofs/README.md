# Contributing a proof

Use the [proof commands](../../proofs/README.md) to build, audit and replay
the Lean project. These checks run separately from `make check`.

## What the proof establishes

Name the model property a theorem proves and the assumptions it requires.
Never describe the package as “formally verified”.
Review the statement against [Core's rules](../../docs/semantics.md) and the
native implementation. If they disagree, resolve the discrepancy before using
the theorem as evidence.

The native bridge compares selected inputs with an installed wheel. Proving
that every execution implements the model would also require a proof relating
the native program and its machine arithmetic to the model. Certifying a
particular solver result requires a certificate for that input and a sound
checker, with explicit assumptions about compilation and input decoding.

## Add or change a theorem

1. Write down the claim, callers, units, input domain and boundary cases.
   Check the expanded types. The domain must contain real inputs, and the
   choice of type alone must not imply the conclusion.
2. Write the [plain explanation](#explain-the-proof) and have the definitions
   and statement reviewed before proving them. Keep the mathematical definition
   separate from any optimized evaluator.
3. Put definitions and lemmas under `proofs/NetGraphCore/`. Document each
   declaration and comment each substantive proof step. Import model modules
   from `proofs/NetGraphCore.lean` and check modules from `proofs/Checks.lean`.
4. Add executable examples to `proofs/Checks/Examples.lean`. Derive the
   expected inputs and outputs in `proofs/cases.json` independently by hand.
   For a native comparison, include a plausible wrong result the check rejects.
5. Run `check`, `replay` and `test`. Run `bridge` for a theorem connected to
   the native API. Native code changes also need the [project checks](../../AGENTS.md).
6. Have an independent reader check the statement, proof, assumptions and
   evidence. Include the definitions, proof, examples, explanation and any
   contract change together.

For integer calculations, prove both the unbounded result and the limits on
machine inputs, products, intermediate sums, cumulative counters and sentinels.
State any rounding assumptions. Graph models must preserve parallel edges,
self-loops, EdgeId order and the distinction between an excluded link and a
link with zero capacity.

## Explain the proof

Give each theorem a section under `docs/formal/theorems/`. Follow the
[round-robin example](../../docs/formal/theorems/round-robin.md).
An engineer who does not read Lean should be able to restate the result and
its assumptions, follow each inference and recompute the example.

Explain each symbol and unit at first use. Show what each helper lemma or
imported fact contributes. Include a worked example, a boundary case and a
counterexample for each necessary restriction that can fail. For example,
after five units split across three sources, the sixth goes to source 2.
Restarting at source 0 also conserves the total, so a sum check alone misses
that mistake.

## Audit and release

- `proofs/Checks/audit.py` checks source restrictions and module imports.
  Keep audit metaprogramming in `proofs/Checks/`. The compiled audit discovers
  declarations, including helpers and generated declarations, and checks
  transitive axioms and executable cases. [Fresh replay](../../proofs/README.md#checking-the-proofs-from-the-source-archive)
  uses Lean's own kernel again in a clean environment.
- `dev/proofs/test_tool.py` checks that forbidden source constructs, imported
  axioms, unfinished proofs, a disabled audit and an invalid declaration
  bypassing the kernel are detected. It also checks native comparisons and
  artifact identity. `--preflight-only` omits the Lean build and replay tests.
- Keep `lean-toolchain` aligned with the mathlib revision in `lakefile.toml`
  and its dependencies in `lake-manifest.json`. A pin change requires a
  rebuild, audit, replay and negative controls. Routine checks use the pins
  and never run `lake update`.
- The [verification workflow](../../.github/workflows/proofs.yml) checks the
  model, the extracted source distribution and the installed wheel. Keep
  `proofs/.lake/` out of the explicit source archive in `pyproject.toml`.
  Mirror the file rules in `dev/stubs/check_contents.py`. The archive must
  work without `dev/` or Git metadata. The wheel contains no proof sources.
- Require all three checks before merging. For a [release](../../CONTRIBUTING.md#release-process),
  verify the branch before tagging. The [release workflow](../../.github/workflows/release.yml)
  checks the release artifacts and `dev/proofs/package.py` verifies their
  hashes again before publication.
