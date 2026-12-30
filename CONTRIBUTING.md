# Contributing to NetGraph-Core

This guide explains how to set up a development environment, which checks to run before you submit a
change, and how releases are made.

## Development setup

NetGraph-Core is a C++ library with CPython bindings, so you need tools for both languages.

- Python 3.11 or newer
- a C++20 compiler and standard library that support ranges and `std::span`
- Bash and Make for the commands on this page

CMake 3.23 or newer and Ninja are needed as well. `make dev` installs both into the virtual
environment. Pip can install a prebuilt wheel without a C++ toolchain.

```bash
git clone https://github.com/networmix/NetGraph-Core.git
cd NetGraph-Core
make dev
source venv/bin/activate
```

`make dev` creates `./venv` if it does not exist, builds the package in editable mode, installs the
development dependencies and sets up the pre-commit hooks.

In a linked Git worktree, run `bash .superset/workspace.sh setup` instead. It gives the worktree its
own environment and leaves the Git hooks, which all worktrees share, as they are.

## Running the checks

Run this before you submit a change:

```bash
make check
```

It rebuilds the extension and then runs `make check-ci`, which CI runs too: formatting and lint with
Ruff, types with Pyright, the
[policy fixtures](https://github.com/networmix/NetGraph-Core/blob/main/tests/reference/policy/README.md),
the C++ tests with and without the private test hooks, and the Python tests. The checks do not change
source files. Python imports the editable package directly from the checkout, but a change to C++ code
takes effect only after a rebuild.

You can also run single suites:

```bash
make cpp-test       # C++ tests (GoogleTest) with the private hooks
make cpp-test-off   # C++ tests without the hooks, as the library is shipped
make test           # Python tests (pytest)
make sanitize-test  # C++ tests with ASan and UBSan
make tsan-test      # C++ tests with ThreadSanitizer
make cov            # coverage of both suites, in its own environment and builds
```

After a change to C++ code, run `make sanitize-test` and `make tsan-test` too, since `make check` does
not include them.

To fix formatting and simple lint errors, use the commands that edit files:

```bash
make format   # Ruff formatting
make hooks    # all pre-commit hooks, including Ruff fixes and whitespace
```

The hooks run Pyright from the environment that `make dev` created, because Pyright needs the built
extension to resolve the imports of the package.

## Type stub

`python/netgraph_core/__init__.pyi` is generated from the compiled module. After you change the
signature or docstring of a binding, or the docstring of the package, regenerate it with
`bash dev/stubs/run.sh generate` and commit the result. `make stubs-check`, which also runs in CI, fails
if the stub is out of date or if the typed example clients no longer pass their checks.

## Documentation of behaviour

[docs/semantics.md](docs/semantics.md) defines what the library computes. If you change something a
caller can observe, such as a result, an order, an error or a default, update that page in the same
change. The Python tests run its examples and the quick start of the README and compare what they
print with the text.

## Releases

Pushing a `vX.Y.Z` tag starts the [release workflow](.github/workflows/release.yml).
The workflow builds and tests the source distribution and wheels, then publishes them to PyPI.
NetGraph declares a compatible Core version range, so release Core before a NetGraph release
that requires it.

1. Move the pending notes in `CHANGELOG.md` into a new section `## [X.Y.Z] - YYYY-MM-DD` with the date
   of the tag. Mark every change that breaks callers as **BREAKING**.
2. Set `version` in `pyproject.toml` to the same `X.Y.Z`. The release workflow refuses to publish if
   the tag and this value differ.
3. Commit and push these changes, and wait until the tests have passed.
4. Create and push the tag:

   ```bash
   git tag vX.Y.Z
   git push origin vX.Y.Z
   ```

`make publish-test` and `make publish` upload the contents of your local `dist/` to Test PyPI and PyPI.
Use `make publish` only in an emergency, because it bypasses the tests of the release workflow.
