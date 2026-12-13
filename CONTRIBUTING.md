# Contributing to NetGraph-Core

This document provides guidelines for setting up your development environment and submitting contributions.

## Development Setup

NetGraph-Core is a hybrid C++/Python project. You will need:

- Python 3.11+
- Bash and Make for the commands below
- A C++20 compiler and standard library with support for ranges and `std::span`
- CMake 3.23+
- Ninja (the C++ test runner uses it; `make dev` installs CMake and Ninja into the venv)

### 1. Clone the repository

```bash
git clone https://github.com/networmix/NetGraph-Core.git
cd NetGraph-Core
```

### 2. Create a virtual environment and install dependencies

We use a `Makefile` to simplify development tasks.

```bash
make dev
source venv/bin/activate
```

`make dev` creates `./venv` if needed, installs the development dependencies
and installs pre-commit hooks. In a linked worktree, use `bash .superset/workspace.sh setup`
to install the package and dependencies without replacing shared Git hooks.

## Workflow

### Running Tests

`make check` rebuilds the editable extension and runs `make check-ci`. This checks
Ruff formatting and lint, Pyright, the [policy fixtures](https://github.com/networmix/NetGraph-Core/blob/main/tests/reference/policy/README.md)
and the pytest guard. It runs the C++ tests with and without the private test hooks,
then the Python tests. These checks leave source files unchanged.

```bash
make check
```

Run specific test suites:

```bash
make cpp-test       # C++ tests (GoogleTest), private hooks on
make cpp-test-off   # C++ tests without the hooks (the shipped configuration)
make test           # Python tests (pytest)
make sanitize-test  # C++ tests under ASan/UBSan (required for C++ changes)
make tsan-test      # C++ tests under ThreadSanitizer (required for C++ changes)
make cov            # Coverage of the C++ and Python suites (its own venv and builds)
```

### Code Style

- **Python**: We use `ruff` for linting and formatting, and `pyright` for static type checking.
- **C++**: We follow standard C++20 practices.

Apply fixes (these edit files):

```bash
make format   # ruff formatting
make hooks    # every pre-commit hook, including ruff --fix and whitespace fixers
```

The commit hook and `make hooks` run Pyright as `make lint` does, from the `make dev` venv: it
needs the built extension to resolve the package's imports.

### Type Stub

`python/netgraph_core/__init__.pyi` is generated from the compiled module. After changing a
binding's signature or docstring or the package docstring, run `bash dev/stubs/run.sh generate` and commit the stub;
`make stubs-check` (also in CI) fails when the stub drifts or the typed client checks fail.

### Behaviour Documentation

[docs/semantics.md](docs/semantics.md) is the maintained statement of what the library computes.
A change to observable behaviour (a result, an order, an outcome, an error, a default) updates it
in the same change, and its examples must still print what the document shows:
`tests/py/test_docs_examples.py` runs them, and README's quick start, in the Python tests.

## Release Process

Releases are automated via GitHub Actions when a new tag is pushed.

1. Move the pending notes into a new `## [X.Y.Z] - YYYY-MM-DD` section in `CHANGELOG.md`,
   dated the day you tag. Mark anything that breaks consumers as **BREAKING**.
2. Bump `version` in `pyproject.toml` to the same `X.Y.Z`. Release CI compares the tag
   with this value and refuses to publish on a mismatch.
3. Commit and push the release changes. Wait for the tests to pass before tagging.
4. Create and push a matching tag:

   ```bash
   git tag vX.Y.Z
   git push origin vX.Y.Z
   ```

5. The CI pipeline builds wheels and the sdist, tests them, and publishes to PyPI via
   Trusted Publishing. `make publish` / `make publish-test` upload whatever is in your
   local `dist/` and are for Test PyPI or emergencies only -- real releases go through
   the tag.
