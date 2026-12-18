# Neko-TOP guide for AI agents

Neko-TOP is a topology-optimisation extension of
[Neko](https://github.com/ExtremeFLOW/neko), a spectral-element CFD library.
Fortran 2008, built with CMake. Documentation: `documentation/pages/`
(published at https://extremeflow.github.io/neko-top/).

## Repository map
- `sources/`, the library `libneko-top.a`; drivers in `sources/drivers/`.
- `examples/`, runnable cases; `run.sh` executes them.
- `tests/`, `unit/` (pFUnit), `regression/`, `shared/` (test modules).
- `documentation/pages/`, `user_guide/`, `dev_guide/`, `tutorials/`, `theory/`.
- `scripts/`, helpers for `setup.sh` / `run.sh` (`dependencies.sh`).

## Setting up, building and running (users)
- Case files: read `documentation/pages/user_guide/configuration.md`, then
  `examples.md`, `design_types.md`, `mapping_cascade.md` and
  `objectives_and_constraints.md` in the same folder. To set up, explain or
  modify a case, use `.agents/skills/neko-top-case-setup/SKILL.md`.
- To build or test, use `.agents/skills/neko-top-build-test/SKILL.md`; the
  human guide is `documentation/pages/user_guide/installation.md`.
- Neko itself (case-file basics, meshing, user files, code conventions): read
  `$NEKO_DIR/AGENTS.md` (if present) and its skills. If `NEKO_DIR` is unset,
  run `./setup.sh` once and read `external/neko/AGENTS.md`; before any build
  it can be read at `AGENTS.md` on branch `neko-top` of
  https://github.com/ExtremeFLOW/neko, the branch `setup.sh` clones by
  default. Do not copy it.
- `NEKO_DIR` is both the Neko source checkout and its install prefix. Unset,
  it is `external/neko`; a relative value is resolved under `external/`.
  `./setup.sh` configures, builds and installs Neko in place when the tree
  has `configure.ac` and is not yet configured (always with `--clean-neko`).
  An install without `configure.ac` is reused as is. Empty or missing: cloned.
- `prepare.env` (gitignored, repo root) is sourced by `setup.sh` and `run.sh`;
  put `NEKO_DIR`, `CUDA_ARCH` and module loads there.
- The device backend (CPU, CUDA, HIP) of Neko-TOP is read from Neko's
  `neko.pc`: it must match the Neko in `NEKO_DIR`. CUDA needs `CUDA_ARCH`.
- `./run.sh <example>` stages the example in `logs/<example>`, runs it with
  `mpirun` (or `srun`), then moves the output to `results/<example>`. An
  example with existing results is skipped; add `-r` to rerun. It needs
  `rsync` and `python3`, and runs on all physical cores unless given `-p N`.
  A name that matches no example stops it with exit status 1 before anything
  runs. Any text on stderr makes a run fail and leaves it in
  `logs/<example>/`; `.agents/skills/neko-top-case-setup/SKILL.md` says how
  to read the result.
- Builds run with as many parallel jobs as the build tool chooses. On a
  machine with little memory pass `./setup.sh -j N`, and build the examples
  beforehand (`./setup.sh -e -j N`, or `cmake --build build --target
  Examples --parallel N`), so that the build in `run.sh` has nothing left.

## Writing tests
- Suite: `ctest --test-dir build -LE sensitivity_slow` after `cmake --build
  build`; expect tens of minutes. A bare `ctest` exits non-zero by design
  unless the slow sensitivity tier (about an hour) is opted in with
  `NEKO_TOP_RUN_SENSITIVITY_REGRESSION=1`. Labels: `ctest --test-dir build
  --print-labels`.
- Every sensitivity (adjoint) needs a finite-difference test, see
  `.agents/skills/neko-top-extend/SKILL.md`.
- Tolerances in numerical tests must follow the working precision `rp`
  (single or double): use `NEKO_EPS` from Neko's `math` module.

## Contributing
Read `documentation/pages/dev_guide/contributing.md` and `code-structure.md`.
- Branch from `develop`; CI must pass.
- Style: 80 columns, `findent` formatting (flags in `contributing.md`), kinds
  only from Neko's `num_types` (`rp`, `dp`), never `real*8`. The lint gate is
  the `flint` score, not below `develop`'s; CI averages the three directory
  scores (`.github/workflows/check_linting.yml`). After `pip install -r
  .github/actions/flint/requirements-flint.txt`:
  ```sh
  for d in sources examples tests; do PYTHONPATH=.github/actions/flint/compat \
    flint score $d -d 10 -r flinter_rc.yml; done
  ```
- Every procedure and type gets a Doxygen docstring (`!>`), British English.
- A new run-time-selectable type is registered in one of two ways. Simulation
  components and source terms: add them to `register_simcomps` /
  `register_source_terms` (`sources/neko_top.f90` calls them from
  `neko_top_register_types()`). Objectives, constraints, mappings, designs and
  optimisers: add a `case` and a `KNOWN_TYPES` entry in their `*_factory` file.
- A new source file must be listed in the `CMakeLists.txt` of its folder. A
  new example folder also needs its own `CMakeLists.txt` and an
  `add_subdirectory` line in `examples/CMakeLists.txt`.
- Docs: a new case-file option or type needs its page under
  `documentation/pages/user_guide/` updated in the same change.
