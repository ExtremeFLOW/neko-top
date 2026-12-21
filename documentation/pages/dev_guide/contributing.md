# Contributing {#contributing}

This document describes the guidelines for contributing to Neko-TOP. Neko-TOP is
a topology optimization code based on the Neko library. As such, the guidelines
for contributing to Neko-TOP are the same as those for contributing to Neko.
Please refer to the documentation of [Neko](https://neko.cfd) for more details.

AI coding agents find their guidance in `AGENTS.md` at the root of the
repository and in the task skills under `.agents/skills/`.

## Checks for the Pull Request

When a pull request is submitted, a series of continuous integration tests will
be run. A pull request will not be accepted nor merged into `develop` until it
passes the test suite.

- The pull request should be based on the `develop` branch.
- The pull request should pass the test suite.  
  The test suite can be built locally by executing `./setup.sh -t` in the root
  directory of the repository, and run with `ctest --test-dir build` or
  `tests/test.sh`, see \ref testing.
- The pull request should not introduce any new warnings or errors from the
  compilers.  
  Warnings are enabled in the `Debug` and `Testing` build types, but are not
  promoted to errors by default. CI's compile check builds `Debug` with
  `-DCMAKE_COMPILE_WARNING_AS_ERROR=ON` (a CMake option, needing CMake
  3.24 or newer) to turn them into failures. Reproduce this locally with:
  ```sh
  cmake -B build -S . -DCMAKE_BUILD_TYPE=Debug \
        -DCMAKE_COMPILE_WARNING_AS_ERROR=ON
  cmake --build build --parallel
  ```
  (with `NEKO_DIR` and the other dependency locations set as for
  `./setup.sh`; `setup.sh` itself discards `CMAKE_VARIABLES`, so the option
  cannot be passed through it).
  On an older CMake, the flag is silently ignored and warnings will not fail
  the build locally; rely on CI in that case.
- The pull request should adhere to the code style guidelines.  
  The flint tool (the `flinter` Python package) can be used to check the code
  style. CI runs `flint score <directory> -d 10 -r flinter_rc.yml` for each of
  `sources/`, `examples/` and `tests/` in the root directory of the repository
  for a score, and `flint lint -r flinter_rc.yml <file>` for the report on
  changed files (`.github/workflows/check_linting.yml`); the score must not
  fall below that of the base branch. Please note that the flint tool is not
  included in the repository. CI installs the pinned versions with
  `pip install -r .github/actions/flint/requirements-flint.txt` and puts
  `.github/actions/flint/compat` on `PYTHONPATH`, which provides the
  `pkg_resources` module that flinter needs (see the comment in
  `requirements-flint.txt`).

### Formatting and Linting Tools

In order to simplify compliance to the formatting and linting rules the
following tools can be used:

- [findent](https://pypi.org/project/findent/)

#### findent

This tool can be used to enforce these rules by assigning the following
options, which are those CI uses (`.github/workflows/check_formatting.yml`;
install it with `pip install -r .github/workflows/extra/requirements-formatting.txt`).

- `-Rr` Auto fill end statements with type of block and name.
- `-i2` Default indentation.
- `-d3` Indentation for do loops.
- `-f3` Indentation for if statements.
- `-s3` Indentation for select case statements.
- `-c3` Negative Indentation for case statements.
- `-w3` Indentation for where statements.
- `-t3` Indentation for type statements.
- `-j3` Indentation for interface statements.
- `-k5` Indentation for continuation lines (-: no change, d: default).
- `--ws_remred` Remove redundant white space.
- `--openmp=0` Indentation for OpenMP directives (0: follow the code, 1: flush left).
