# Testing {#testing}

\note This section is under construction.


\warning The use of pFUnit requires an up to date version as there are issues in
the pFUnit CTest macros that are fixed in the latest version. In particular the
fix was included in version 4.7.1 of pFUnit.


## Unit Testing {#testing-unit}

The unit tests are pFUnit tests (`.pf` files) in `tests/unit/`, one
subdirectory per area (`adjoint`, `checkpointing`, `constraints`, `design`,
`mapping`, `mma`, `objectives`, `optimizer`, `problem`, `sensitivity`, ...;
`tests/shared/` holds code shared between tests). A test is registered with
`add_pfunit_ctest` in the `CMakeLists.txt` of the directory that holds its
`.pf` file, and a new directory needs an `add_subdirectory` line in
`tests/unit/CMakeLists.txt`; the header of that file describes the procedure.
Every unit test carries the label `unit`.

The ranks a test runs on are set per test (`MAX_PES`): tests listed in the
shared `PFUNIT_TEST_SOURCES` run on two ranks on CPU and one on a device, and
tests registered with their own rank count (for example `problem-time_window`
on two ranks) run on that count on every backend.

Three lint checks are registered as tests too, labelled `lint` and `unit` so
that `ctest -L unit` runs them:

- `lint_test_depends`: every `DEPENDS` entry of a test names an existing test.
- `lint_mpi_bindings`: every MPI call in the library goes through an `mpi_f08`
  interface (it inspects the built library with `nm`).
- `lint_pfunit_test_sources`: the `.pf` paths given to `add_pfunit_ctest` are
  relative, so that pFUnit does not write generated files into the source tree.

## Running the tests {#testing-running}

Build with `./setup.sh -t` (this builds the tests but does not run them), then
select tests with `ctest --test-dir build` and a label:

| Label | Selects |
|---|---|
| `unit` | the pFUnit tests and the lint checks above |
| `regression` | the regression tests below, including the slow sensitivity tier (reported as skipped unless opted in), but not its sentinel |
| `sensitivity` | the sensitivity regression tests, with the slow tier sentinel |
| `sensitivity_slow` | the slow sensitivity tier and its sentinel |
| `valgrind` | the valgrind regression tests |
| `rugby_ball` | the Borrvall & Petersson rugby ball tests |
| `validation` | the validation tests, when registered |

`tests/test.sh [--procs N] unit|regression|sensitivity|mma` (or `-a` for all)
wraps these: `unit` and `regression` run `ctest -L <name>`, while
`sensitivity` and `mma` run `tests/regression/sensitivity/run.sh` and
`tests/regression/mma/run.sh`.

The tests run with one OpenMP thread per rank, which only matters if Neko was
built with OpenMP: both `ctest` (through `tests/CTestCustom.cmake`, copied to
the build tree) and `tests/test.sh` set `OMP_NUM_THREADS=1` when it is not set
in the environment. Export another value to test threaded runs. Tests that set
`OMP_NUM_THREADS` themselves, such as the valgrind and checkpointing tests,
always run with one thread.

The sensitivity regression tests compare the adjoint gradient with finite
differences. The fast tier (the unsteady cases) always runs. The slow tier (the
steady-state cases, about 50 minutes in total) is skipped unless `NEKO_TOP_RUN_SENSITIVITY_REGRESSION` is set to a non-empty
value. A sentinel test fails when it is not set, so an unfiltered `ctest`, and
`ctest -L sensitivity`, exit non-zero unless the slow tier is opted in; use
`ctest -LE sensitivity_slow` to run everything else.

## Continuous integration {#testing-ci}

The workflows are in `.github/workflows/`:

- `check_compile.yml` builds Debug with `-DCMAKE_COMPILE_WARNING_AS_ERROR=ON`
  for several backends, compilers and precisions. On the CPU backend only, it
  also runs `ctest -L unit`, builds the examples and runs a shortened rugby
  ball.
- `check_scripts.yml` runs `./setup.sh --examples --tests`, the TGV and a
  shortened rugby ball, and `./tests/test.sh --procs 2 mma unit`.
- `check_valgrind.yml` runs `ctest -L valgrind --parallel 1`.
- `check_formatting.yml` (`findent`) and `check_linting.yml` (`flint`) check the
  style, see \ref contributing.
- `documentation.yml` builds this documentation with Doxygen.

## Build types {#testing-build-types}

`./setup.sh -t` builds tests and, unless a build type is already chosen
(the `CMAKE_BUILD_TYPE` environment variable), defaults `CMAKE_BUILD_TYPE` to
`Testing`. `Testing` is an optimised configuration (`-g -O2` for GNU, debug
symbols kept) with the same warning set as `Debug`, so the test suite runs at
a realistic speed while still surfacing compiler warnings. See the
[setup script variables](@ref installation-setup) for the other build types
and `CMAKE_BUILD_TYPE`.

## Test logs {#testing-logs}

Neko-TOP has its own log, `nekotop_log` from the `nekotop_logger` module, next
to Neko's `neko_log`; see [Logs](@ref examples-logs) for what goes where. The
tests that set log files in their CMake `ENVIRONMENT` name them
`<test>_neko.log` (`NEKO_LOG_FILE`) and `<test>_neko-top.log`
(`NEKO_TOP_LOG_FILE`) so that the logs of different tests do not overwrite
each other. A test that reads its log, for instance to count warnings, needs
`NEKO_TOP_LOG_FILE` set; otherwise the Neko-TOP log goes to the standard
output.

## Runtime checks {#testing-runtime-checks}

GNU builds can additionally enable bounds/do/pointer/recursion checking,
floating-point exception traps and poisoned values for uninitialised variables
via `-DNEKO_TOP_RUNTIME_CHECKS=ON` (default `AUTO`). Setting `AUTO` enables
runtime known passing checks for `Debug` builds and disables them otherwise.
Setting `ON` enables all runtime checks regardless of the build type, and
setting `OFF` disables all runtime checks.

### Known failing tests with runtime checks enabled

- Several tests currently fail with it enabled, due to collapsed-index loops in
the sources (for example `x(i,1,1,1)` with `i` running over the whole array,
which `-fcheck=bounds` rejects).

## Regression testing {#testing-regression}

`tests/regression/mma/run.sh` and `tests/regression/sensitivity/run.sh` are
developer scripts that run their regression cases directly against an
already-built `reg_mma_bin` / `sensitivity_regression_driver`, independently
of `ctest`. Both locate the binary in the build tree (its
`RUNTIME_OUTPUT_DIRECTORY`) via `NEKO_TOP_BUILD_DIR`, which defaults to
`<repo root>/build` -- the directory `./setup.sh -t` creates -- and can be
set to a differently-named build directory.

### Finite-difference sensitivity checks {#testing-regression-fd}

The sensitivity tests (`tests/unit/sensitivity/`,
`tests/regression/sensitivity/`) compare the adjoint sensitivity of a
functional with one-sided finite differences, using one shared harness,
`tests/shared/sensitivity.f90`. The unit-tier readme,
`tests/unit/sensitivity/readme.md`, documents every key; this section gives
the outline and the regression-tier specifics.

**The check.** The design is perturbed along four directions, each of
largest entry 1 and each paired with the sensitivity:

- `void` and `solid`: a smooth weight on the part of the design at most 0.5,
  respectively above it. They do not use the sensitivity, and see errors
  that are orthogonal to it, or confined to where it is zero.
- `gradient`: the dominant half of the sensitivity, which carries the
  largest coherent signal.
- `local`: the single design node of the largest sensitivity, which is the
  node the former single-point check perturbed. The `local` rows are that
  check's rows.

For each direction the harness writes the error of every step and its
two-point and three-point Richardson extrapolations to zero step. A run
asserts, per direction, that the extrapolated errors at the smallest step
are within `optimization.fd_test_tolerance` (`fd_test_local_tolerance` for
`local`, when set). For `local` it also asserts the first-order error at the
smallest step, as the former check did. A case with
`optimization.fd_test_strict` is judged by the strict criterion on the
first-order sweep of each direction instead. `local` takes the steps of
`fd_test_perturbations` (default `1e-1` to `1e-4`), the other directions
those of `fd_test_global_perturbations` (default `1e-2`, `1e-3`, `1e-4`).
`optimization.fd_test_directions` selects a subset. In a unit case
`fd_test_tolerance` is required.

**The CSV file.** `FD_check_<case>.csv` has one header line and one block of
rows per direction, in the order `void`, `solid`, `gradient`, `local`, with
ten columns: `direction` (1 to 4), `perturbation` (signed), `F0`, `F`,
`pairing`, `scale`, `dFdx`, `error`, `error_extrapolated` and
`error_extrapolated3`. A second run in the same directory appends to the
file, and the reference comparison refuses a file that holds two runs.

**The reference gate.** `tests/regression/sensitivity/FD_check.py`, run after
each case by `run_sensitivity_regression_check.sh`, compares the file with
`reference_data/ref_FD_check_<case>.csv`, direction by direction:

- the set of directions, the number of rows of each and the signed steps
  must match exactly;
- `F0`, `F`, `pairing`, `scale` and `dFdx` must agree to a relative
  `5e-6`, and the `error` column to a relative `1e-2`, the largest over the
  rows of a direction;
- the two extrapolated columns are not compared. They are differences of
  nearly equal errors, at the level of the solver's round-off, and the
  driver asserts them itself;
- a file with a malformed row, a non-finite value, a direction in two
  blocks or steps that do not descend is refused.

The references were generated with two ranks, the rank count of the ctest
lane. The `error` columns of the three volume-constraint targets
(`two_volume_constraints` and the constraint of `objective_and_constraint`)
are round-off, and did not reproduce at one and at four ranks; the previous
comparator and references fail the same way there.

**Direction subsets on the slow cases.** `passive_scalar` and
`scalar_mixing` list `["gradient", "local"]`, for cost: each direction adds
one forward solve per step, and the solves of these two cases are the most
expensive of the suite. The consequence is a coverage limit: those two cases
do not see an error that is orthogonal to the sensitivity, or confined to
where it is zero. Their case files carry the measured times. `scalar_mixing`
lists a four-step ladder for `gradient`, because the strict criterion
needs at least four.

**Timings of the slow tier.** One run each of the whole test, double
precision, CPU, two ranks, as reported by ctest:

| Case                   | Directions          | Time   | TIMEOUT | Share |
|------------------------|---------------------|--------|---------|-------|
| `brinkman_dissipation` | all four            | 808 s  | 1800 s  | 45 %  |
| `viscous_dissipation`  | all four            | 805 s  | 1800 s  | 45 %  |
| `dissipation`          | all four            | 812 s  | 1800 s  | 45 %  |
| `dissipation_weights`  | all four            | 818 s  | 1800 s  | 45 %  |
| `passive_scalar`       | `gradient`, `local` | 2473 s | 5400 s  | 46 %  |
| `scalar_mixing`        | `gradient`, `local` | 3572 s | 7200 s  | 50 %  |

The six together took 9288 s, about 2 h 35 min. `two_volume_constraints` and
`objective_and_constraint` were not timed in this tier. These are single
runs, not a basis for changing a `TIMEOUT`.

**Showing that the check fails.** The test-only variable
`NEKO_TOP_FD_INJECT` adds a known error to the sensitivity (values `scale`,
`local`, `orthogonal` and `exterior`), and registered unit tests require the
run to fail on the direction the error is aimed at. The readme describes the
values and the tests.

### Steady FD cases run to the end time {#testing-regression-steady}

The steady regression sensitivity cases `viscous_dissipation`,
`brinkman_dissipation`, `dissipation` and `dissipation_weights` run every
forward solve to the end time. Their `steady` simulation component stays in
place and still writes `steady_state_data.csv`, but its `tol` is `-1.0`. The
criterion is a norm and cannot be negative, so the fluid is never frozen. The
cases carry a comment saying so.

**Why.** The numbers in this section are those of the `local` direction, the
former single-point check. The finite-difference (FD) check compares an
unperturbed solve with perturbed solves. With the former `tol` of 1e-10 the two
did not stop at the same step: in the former references the objective of every
perturbed solve equals the run-to-end value to round-off, while the base
objective differs from it by 2e-14 to 4e-13 relative. At the smallest step,
h = 1e-4, the difference quotient amplifies that difference into up to a few per
cent of the FD error, and the former references contained that artefact. The
table gives the deviation of the h = 1e-4 FD error from the linear-in-h trend
fitted on h = 1e-2 and 1e-3 (magnitudes), computed from the former references
and from the regenerated ones.

| Case                   | Former references | Run to the end |
|------------------------|-------------------|----------------|
| `viscous_dissipation`  | 4.2e-2            | 2.0e-4         |
| `brinkman_dissipation` | 5.2e-2            | 4.9e-4         |
| `dissipation_weights`  | 1.7e-2            | 5.5e-4         |
| `dissipation`          | 3.3e-3            | 4.4e-4         |

**Why not a tighter tolerance.** The steady criterion is the change between
consecutive steps divided by dt. In the run-to-end solves of these cases,
sampled every 50 steps, the criterion of the base solve is set by the pressure:
1.7e-8 at step 450, 9.0e-10 at step 500, 3.1e-9 at step 550, and between
8.7e-11 and 4.4e-10 from step 600 to step 1000, while the velocity part stays at
or below 8.1e-13 from step 650. It does not decrease steadily, so the step at
which a tolerance near 1e-10 is first met is set by noise. The perturbed solves
decay more slowly, with a criterion roughly proportional to the step: at step
1000 its pressure part is 2.2e-7 to 6.1e-7 at h = 1e-1 and 1.4e-10 to 1.7e-9 at
h = 1e-4, and none of them is below 1e-10 at a sampled step. Any tolerance in
that range therefore stops the base and the perturbed solves at different
steps, or not at all.

**References.** The four references were regenerated from the corrected cases
(double precision, CPU, 2 ranks). The objective column is unchanged to
round-off (at most 2.2e-15 absolute), the FD-estimate column changed by at most
4.7e-9 absolute (at h = 1e-4) and the error column by up to 5.5 % relative, at
h = 1e-4. The comparison tolerances in `FD_check.py`, the per-case
`fd_test_tolerance` bounds, the FD steps and the ctest timeouts are unchanged.

**Exceptions.** `passive_scalar` keeps its steady freeze; it was not
re-measured for this change. `scalar_mixing` freezes the fluid by design.

**Adding a steady FD regression case.** Either make sure that the base and all
perturbed solves freeze at the same step (compare `steady_state_data.csv`), or
run to the end time with a negative `tol`. Do not rely on a freeze step when
generating a reference.

## Validation tests {#testing-validation}

Validation tests reproduce published results and run for hours, so they are
not registered by default. Configure with `-DNEKO_TOP_VALIDATION_TESTS=ON` to
register them, and select them with `ctest -L validation`. They do not carry
the `regression` label, so `ctest -L regression` never runs them.

- `borrvall_rugby_ball_validation_0p8` runs the Borrvall & Petersson (2003)
  rugby ball with a fluid volume fraction of 0.8 (about 80 minutes on eight
  MPI ranks; set `NEKO_TOP_RUGBY_BALL_RANKS` to use another count). It checks
  that the final objective is within 2% of the paper's 31.75, that the final
  design is feasible, and that the paper's stopping rule is met before the
  last iteration.

The fast `borrvall_rugby_ball_regression` test runs the same physics on a
small mesh for a few iterations and compares the whole optimization history
with a stored reference. It is part of the default suite.

## Case-file schema tests {#testing-schema}

The JSON Schemas under `documentation/schemas` and the validator
`scripts/python/validate_case_schema.py` (see \ref validating_case_files) are
tested by pytest tests in `tests/schema`. They need neither pFUnit nor MPI, and
no Neko-TOP build: only Python with the packages in
`tests/schema/requirements.txt` (`jsonschema>=4.18`, `referencing`, `json5` and
`pytest`) and a Neko whose installed schemas Neko-TOP's build on.

```bash
pip install -r tests/schema/requirements.txt
ctest --test-dir build -L schema
```

### How they run under CTest {#testing-schema-ctest}

`tests/schema/CMakeLists.txt` registers every `tests/schema/test_*.py` as one
CTest test named `schema_<module>` (for example `schema_test_tables`), with the
labels `schema` and `unit`. Each is run through `tests/schema/run_schema_tests.py`,
which first checks that the Python packages import and that
`validate_case_schema.load_all()` finds a Neko whose schemas are compatible
(they contain the registered-type fallback, see
\ref validating_case_files_neko), and then calls pytest.

- **Neko's schemas.** CMake looks for Neko's `case-file.schema.json` in
  `${neko_PREFIX}/share/neko/schemas`, `${NEKO_DIR}/share/neko/schemas` and
  `${NEKO_DIR}/doc/schemas`, and stores the directory in the cache variable
  `NEKO_SCHEMA_DIR`. Configure with `-DNEKO_SCHEMA_DIR=<dir>` to override the
  search. The value is passed to the tests as the `NEKO_SCHEMA_DIR` environment
  variable. If CMake finds nothing the tests are still registered, and the
  validator searches again at run time.
- **Skipping.** When a Python package is missing, or the Neko schemas are
  missing or too old, `run_schema_tests.py` exits with `77`, which CTest reports
  as *skipped*. A skip must not read as a pass where the schemas are supposed to
  be checked, so in CI export `NEKO_TOP_REQUIRE_SCHEMA_TESTS=1` in the
  environment of `ctest`: the same condition is then a failure. A mistake in
  Neko-TOP's own schemas is a failure either way.

### What each module tests {#testing-schema-modules}

| Module | Tests |
|---|---|
| `test_files.py` | Every schema is well-formed draft 2020-12, its `$id` matches its path, its references resolve and it uses only keywords that Neko's own checker supports. |
| `test_factories.py` | The type names a schema accepts equal the labels of the `select case` in the Fortran factory or allocator that builds that family, and the branch of user-registered types excludes every built-in name. |
| `test_registered_types.py` | Objectives, constraints, designs and solvers of a user-registered type: any other `type`, a built-in name in another case included, is accepted with free keys, while a missing or malformed `type`, a built-in name with trailing blanks, and a built-in type with a bad parameter are rejected. Checked against Neko-TOP's part of the root. |
| `test_tables.py` | Table-driven rows, each a fixture with a few edits: values the code accepts, values on which it aborts, and the other families of rule. Checked against Neko-TOP's part of the root only. |
| `test_case_files.py` | Every `examples/**/*.case` and `tests/**/*.case` of the repository: against Neko's root, and against Neko-TOP's part of the root. |
| `test_validator_cli.py` | The exit codes and the schema-directory discovery of the validator. |

The fixtures `tests/schema/fixtures/topopt_steady.case`,
`topopt_unsteady.case` and `neko_driver.case` are the valid bases that the table
rows edit.

### Neko's schemas and Neko-TOP's {#testing-schema-layers}

A Neko-TOP case is a Neko case. The root schema is
`allOf: [Neko's root, Neko-TOP's part]`, so a file that the Neko-TOP root
accepts is always accepted by Neko's root, and the tests keep the two apart:

- **Neko's layer.** `test_case_files.py` validates every case file of the
  repository, the fixtures included, against Neko's own root. There is no list
  of exceptions and no expected error. When a change of Neko's schemas makes
  one of these tests fail, update the case file; the tests stay as they are.
- **Neko-TOP's layer.** The table rows of `test_tables.py` and the case files
  in `test_case_files.py` are checked against Neko-TOP's part of the
  root alone (the `top_validator` fixture of `conftest.py`). They hold rules of
  Neko-TOP only, so no rule of Neko's schemas is repeated in them.

Keep it that way when adding tests: do not assert what Neko's schemas accept or
reject for a key that Neko owns, and do not inspect the contents of Neko's
schema files. The one thing the suite requires of Neko's schemas is the
registered-type fallback (see \ref validating_case_files_neko).

### Adding or changing a type {#testing-schema-factories}

`test_factories.py` compares the schema with the Fortran. The families are in
`FACTORY_FAMILIES` (mapping, objective, constraint, design, optimizer and state
recovery), each naming the schema file, the definition, the factory source file
and the factory or allocator subroutine that holds the `select case`. The
registrations of simulation components and source terms are compared with the
`register_*` calls, and the adjoint boundary conditions with the factories of
`sources/adjoint`.

Objectives, constraints, designs and optimizers can also be of a type
registered in user code (`register_objective` and its siblings), which the
schema cannot know. Their union has one more branch, `registered<Family>`,
that accepts any other `type` with free keys and excludes the built-in names,
with or without trailing blanks, with a pattern. `REGISTERED_FAMILIES` in
`test_factories.py` checks that the pattern matches every built-in label and
no other case or leading-blank form of it, so a new built-in type is added to
that pattern as well as to the union.

When a type is added to, or removed from, one of these factories, the test goes
red until the schema agrees: add the type to the schema file (its `type`
enumeration or `oneOf` branch, with its keys), and add the table rows described
below. A label of a factory that aborts in the shipped drivers (the `simple`
design today) is listed in the sixth column of `FACTORY_FAMILIES` and is not
accepted by the schema. To compare against a modified copy of the sources, for
example to show the test going red, set `NEKO_TOP_FACTORY_SOURCE_ROOT` to the
root of that copy.

### Adding a key {#testing-schema-keys}

A new case-file key is added in three places: the code that reads it, the schema
(the key, its type, its default and required-ness, with a `$comment` citing the
source line), and the user documentation of the key (see
\ref configuration and the pages it links). Then extend the tables of
`tests/schema/test_tables.py`; a rule that is removed from a schema turns its
rows red, so the rows are what keeps a rule from silently disappearing:

- `ACCEPTED_BY_THE_CODE`: `(id, base, edits)` rows for valid values, including
  odd ones that the code reads without complaint.
- `REJECTED_AS_THE_CODE_ABORTS`: `(id, base, edits, where)` rows for values on
  which the code aborts, with a comment naming the source line. `where` is a
  fragment of the path at which the error must be reported.
- `NUMERIC_KEYS` and `ACCEPTS_CONSTANT_NAMES`: `NUMERIC_KEYS` rows are
  `(id, base, path, literal, name)` for a numeric key read through Neko's
  constants lookup; the test checks that the literal and the name are accepted,
  that an empty name is not, and that the literal of the other number kind (an
  integer for a real key) is rejected. `ACCEPTS_CONSTANT_NAMES` holds names
  next to a rule that depends on the value, such as an `_iterations` key.
  `LOOKUP_KEYS` holds the other keys that go through the lookup.
- `OPTIMIZING_RESTRICTIONS`: for a restriction that applies only with an
  `optimization` object. Each row is checked twice: rejected with
  `optimization`, accepted without it.
- `REGISTERED_BY_NEKO_TOP`: for the types that Neko-TOP registers in Neko's
  unions.

`base` is `steady`, `unsteady` or `neko` and selects one of the three fixtures;
`edits` is a dictionary from a dotted path such as
`optimization.design.mapping[0].f_max` to the new value, with `DEL` deleting the
key. The schemas encode structure and aborts only: a rule for input that the
code accepts and runs to completion does not belong in the schema, and a row
for such an input goes in `ACCEPTED_AFTER_THE_TRIM`, where it must be accepted.

When a new check is added, show it going red once: remove or loosen the rule
and confirm that its rows fail.

### Case files of the repository {#testing-schema-known}

`test_case_files.py` checks every case file that git tracks below `examples/`
and `tests/`. Each must pass Neko's own root and Neko-TOP's part of the root
(see \ref testing-schema-layers). There is no list of known failures: a case
file that a schema rejects is fixed, or the schema is, if the code does read
what the file says. Two kinds of file are treated differently, and neither is
a list of files waiting to be fixed:

- **Abort fixtures.** `EXPECTED_REJECTED` names the fixtures built to make the
  code abort. They are left out of both checks, and the schema must reject each
  at the path of its abort.
- **Custom drivers.** A case whose nearest `CMakeLists.txt` sets `DRIVER_TYPE`
  to `"custom"` (or names a `DRIVER` file) is read by a driver of its own, which
  the Neko-TOP schemas do not describe. It is checked against Neko's root only.
  The validator makes the same distinction (see
  \ref validating_case_files_drivers), so nothing is listed in the tests. A
  test directory with a driver of its own sets `DRIVER_TYPE` in its
  `CMakeLists.txt` for this purpose, as `tests/regression/mma` does.

## Keeping test executables in sync {#testing-build-fixtures}

CTest only runs tests; it does not build anything. After editing the sources,
build before testing, or `ctest` runs the executables from the previous build:

```bash
cmake --build build
ctest --test-dir build
```

Some regression tests register their build step as a test of its own, so that
running `ctest` alone keeps their executable in sync with the sources. The CI
job for the valgrind regression tests relies on this, as it runs `ctest`
without a separate build step. In `tests/regression/valgrind/CMakeLists.txt`:

- `regression_valgrind_build` runs `cmake --build` for `reg_valgrind_bin` and
  is the setup test (`FIXTURES_SETUP`) of the `regression_valgrind_bin`
  fixture.
- `regression_valgrind_steady_mixer` and `regression_valgrind_unsteady_mixer`
  require that fixture (`FIXTURES_REQUIRED`).

Concurrent `cmake --build` calls on one build tree race on shared outputs, so
a test that builds in the tree takes the `neko_top_build_tree` resource lock
(`RESOURCE_LOCK`), and CTest then never runs two such tests at once under
`ctest -j`. Of the build tests, only `regression_valgrind_build` takes it at
present; `sensitivity_regression_build` and `borrvall_rugby_ball_build` do not.
