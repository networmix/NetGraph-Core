# Development

- Set up a worktree with `bash .superset/workspace.sh setup`. It gets its own virtual environment, and
  the Git hooks that all worktrees share stay as they are.
- Before you finish a change, run `bash .superset/workspace.sh check`. It rebuilds the Python extension
  and runs lint, types, the C++ tests with and without the private hooks, and the Python tests.
  Importing the editable package does not rebuild changed C++ code.
- After a change to C++ code, also run `make sanitize-test` (ASan and UBSan) and `make tsan-test`
  (ThreadSanitizer). Any error they report must be fixed.
- If a change affects NetGraph, run NetGraph's `dev/check_core_integration.sh` with the absolute path of
  this worktree, so that it tests this build and not the published wheel.

Confirm a defect with a reproducer before you fix it. Tests of maximum flow have to check that the flow
is feasible, conserved and optimal, the last with a cut, on graphs with different costs, excluded nodes
and edges, and cost ceilings (`AbsoluteCost`, `CostStretch`).

After you change the signature or docstring of a binding, regenerate the type stub with
`bash dev/stubs/run.sh generate`. `make stubs-check` compares it with the module and checks the package
contents and typed clients.

A claim about performance needs correct results first and then an A/B/A comparison on one quiet machine,
as described in `dev/perf/README.md`. After changing that tool, run `make perf-tool-test`. CI also runs
it, in one macOS job, because a change to the library can break the tool. Local checks do not replace
CI.

Planned and deferred work is listed in `docs/roadmap.md`. A change that delivers or changes an item
updates its row in the same commit.
