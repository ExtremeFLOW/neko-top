---
name: neko-top-build-test
description: Configure, build and test Neko-TOP - setup.sh flags, the plain CMake route with NEKO_DIR, running the ctest suite or one test by label or regex, the test tiers and labels, and adding a pFUnit unit test and getting it registered.
---

# Neko-TOP Build and Test

Build Neko-TOP, run its tests, or add a unit test (the code under test:
`neko-top-extend`).

## Ground truth

Read these first. Where this skill and the files disagree, the files win.

- `setup.sh` (`-h` lists its options) and `scripts/dependencies.sh`
  (`find_neko`, `find_pfunit`, ...).
- `documentation/pages/user_guide/installation.md`,
  `documentation/pages/dev_guide/testing.md`, the `CMakeLists.txt` files and
  `.github/workflows/check_compile.yml` (what CI runs).

## Build with setup.sh

```sh
./setup.sh -t            # resolve dependencies, build with tests (Testing type)
./setup.sh -d CUDA       # device backend: CPU (default), CUDA or HIP
```

Other flags: `-e` build the examples, `-c` clean `build/` first,
`--clean-neko` also reconfigure Neko (and wipe `build/`), `--docs` build the
documentation, `-q` quiet, `-j N` at most `N` parallel build jobs. `-t` does
not run the suite. CUDA needs `CUDA_ARCH` and `CUDA_DIR` (or `prepare.env`).
When building Neko, any `-d` value but `CPU`, `CUDA` or `HIP` stops the
script (`find_neko`). A first run builds Neko too: expect tens of minutes.

Without `-j`, every build step (Neko-TOP, Neko and any dependency
`setup.sh` builds) runs with as many jobs as the build tool chooses, which
can exhaust a small machine's memory: pass `-j N` there. `run.sh` builds the
`Examples` target without a limit; build it beforehand with `./setup.sh -e
-j N` or `cmake --build build --target Examples --parallel <N>`, and the
build in `run.sh` has nothing left to compile. `setup.sh` passes
`-DBUILD_TESTING` from `-t` on every run, so add `-t` to keep the tests.

`NEKO_DIR` is both the Neko source checkout and its install prefix; `setup.sh`
may configure, build and install Neko in place there (`find_neko`: when the
tree has `configure.ac` and is not configured yet, or with `--clean-neko`),
so use one you are happy to have modified. An installed Neko without
`configure.ac` is reused untouched. The backend is read from the `backend`
entry of `neko.pc`: the `-d` passed must match the Neko in `NEKO_DIR`.

## Build with plain CMake

Use this when `setup.sh` must not touch `NEKO_DIR`, or to rebuild quickly.
Neko must already be installed under `NEKO_DIR` (absolute path; CMake looks
for `lib*/libneko.a` and `lib*/pkgconfig/neko.pc`). pFUnit (`PFUNIT_DIR`,
default `external/pfunit`) and JSON-Fortran must be findable too; `setup.sh`
is the easy way to get them the first time.

```sh
export NEKO_DIR=/absolute/path/to/neko
cmake -B build -S . -DBUILD_TESTING=ON -DCMAKE_BUILD_TYPE=Testing
cmake --build build --parallel <N>     # N jobs; omit N for no limit
```

A change in `sources/` relinks every test executable; for a quick loop build
only one: `cmake --build build --target <test> --parallel <N>`. After changing
`NEKO_DIR` use an empty `build/` or `--fresh` (the lookup is cached).

## Running tests

ctest only runs; it never builds: `cmake --build build` after every change.

```sh
ctest --test-dir build -N                      # list the registered tests
ctest --test-dir build -LE sensitivity_slow    # the normal suite
ctest --test-dir build -L unit --output-on-failure --parallel   # as in CI
ctest --test-dir build -R mapping_finite       # one test, by name regex
```

`tests/test.sh` is a wrapper (`-h`): `unit` runs `ctest -L unit`, the others
call `run.sh` in `tests/regression/`. Tests start several MPI ranks: if
`--parallel` oversubscribes the machine, pass `--parallel <N>`.

Labels (set with `LABELS` in the test CMake files; all of them:
`ctest --test-dir build --print-labels`): `unit` (pFUnit and lint tests, the
FD sensitivity cases; mandatory in CI), `lint`, `sensitivity` (FD checks of
the adjoint, unit and regression), `regression` (against recorded
references), `sensitivity_slow` (steady sweeps), `valgrind`
(`check_valgrind.yml`), `validation` (hours; only with
`-DNEKO_TOP_VALIDATION_TESTS=ON`).

Area labels (`mapping`, `mma`, ...) narrow a run. Rough durations, CPU: lint
and quick pFUnit suites, a few minutes together; each finite-difference case
in `tests/unit/sensitivity/`, a minute or two on one rank (a few dozen), so
`-L unit` run serially is of the order of ten minutes; `sensitivity_slow`,
about an hour.

A bare `ctest` exits non-zero by design: the slow sensitivity tier is skipped
unless `NEKO_TOP_RUN_SENSITIVITY_REGRESSION` is set, and a sentinel test named
`sensitivity_slow_tier_opted_in__...` fails to say so. Use `-LE
sensitivity_slow`, or set the variable to run the slow tier (about 50 minutes
by the timings in `tests/regression/sensitivity/CMakeLists.txt`). A test that
failed to compile is still listed by `ctest -N`: read the build errors, not
only ctest's message.

## Adding a pFUnit unit test

1. Write `<name>.pf` (module name = file name) in the folder of its subject
   under `tests/unit/`. A set-up-free serial test needs only `@test` on an
   argument-less subroutine (`optimizer/mma_optimizer_feasibility.pf`).
   A test with `@test(npes=[n])` **must** have a fixture, a `@TestCase` type
   `extends(MPITestCase)` with `setUp` and `tearDown`, which the test takes as
   `this`; without it the generated driver fails to compile (an error naming
   a PRIVATE component `tree`). Skeleton, after
   `tests/unit/optimizer/steepest_descent_kernels.pf`:
   ```fortran
   module <name>
     use mpi
     use pfunit
     use num_types, only: rp
     implicit none
     @TestCase
     type, extends(MPITestCase) :: test_<name>
      contains
        procedure :: setUp, tearDown
     end type test_<name>
   contains
     subroutine setUp(this)
       class(test_<name>), intent(inout) :: this
     end subroutine setUp
     subroutine tearDown(this)
       class(test_<name>), intent(inout) :: this
     end subroutine tearDown
     @test(npes=[1])
     subroutine my_check(this)
       class(test_<name>), intent(inout) :: this
       @assertEqual(1.25_rp, 1.0_rp + 0.25_rp, 10.0_rp * epsilon(1.0_rp))
     end subroutine my_check
   end module <name>
   ```
   Tests using Neko types also initialise Neko in `setUp`: copy a neighbour.
2. Register it in the `CMakeLists.txt` of that folder, copying a neighbouring
   block (`tests/unit/optimizer/CMakeLists.txt` has several):
   - `add_pfunit_ctest(<name> TEST_SOURCES <name>.pf LINK_LIBRARIES
     Neko-TOP::neko-top MAX_PES <n>)`, with `TEST_SOURCES` **relative** to
     that `CMakeLists.txt`; a `WORKING_DIRECTORY` of its own is optional
     (`tests/unit/mapping/CMakeLists.txt` sets one);
   - `add_dependencies(Unit <name>)`;
   - `set_tests_properties(<name> PROPERTIES LABELS "unit;<area>"
     ENVIRONMENT "NEKO_LOG_FILE=<name>.log" TIMEOUT 120)`;
   - the GNU-only `target_compile_options(<name> PRIVATE
     $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>)` that every
     neighbour has: pFUnit's generated driver has unused variables, which
     fail a build with `-DCMAKE_COMPILE_WARNING_AS_ERROR=ON`.
   A new folder also needs `add_subdirectory(<folder>)` in
   `tests/unit/CMakeLists.txt`; leave its `PFUNIT_TEST_SOURCES` list empty.
3. Make tolerances follow the working precision (single and double are both
   tested): `use math, only: NEKO_EPS` and scale it, as
   `tests/unit/optimizer/optimizer_checkpoint.pf` does, not a fixed number.
4. `cmake --build build` (it re-runs CMake itself when a `CMakeLists.txt`
   changed), then `ctest --test-dir build -R <name> --output-on-failure`. A
   test never seen in `ctest -N` was not registered. If a generated
   `<name>.F90` appears next to the `.pf` (an absolute `TEST_SOURCES` path),
   delete it by hand after fixing the path: it is gitignored, so `git status`
   does not show it.

## What the lint tests enforce

`lint_test_depends`, `lint_pfunit_test_sources` and `lint_mpi_bindings`
(`tests/CMakeLists.txt`, labelled `lint;unit`, seconds each) fail on:

- a `DEPENDS` entry that is not a registered test, such as a build-target
  name, which CTest silently ignores (depend on a test that builds the target,
  e.g. `sensitivity_regression_build`);
- a `TEST_SOURCES ... .pf` path that is absolute or starts with
  `${CMAKE_CURRENT_SOURCE_DIR}`;
- an MPI call linking to the legacy F77 binding (checked on the built library
  with `nm`): every MPI routine a file calls must be in its
  `use mpi_f08, only:` list.

Before handing over, the `-LE sensitivity_slow` suite passes after a fresh
build; say which backends and tiers were not run.
