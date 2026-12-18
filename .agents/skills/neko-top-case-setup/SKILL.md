---
name: neko-top-case-setup
description: Help set up, explain, or modify Neko-TOP topology-optimisation cases, including the optimization object (design, mapping cascade, objectives, constraints, solver) layered on a Neko case file, and run them with run.sh.
---

# Neko-TOP Case Setup

Use this skill when helping with a concrete topology-optimisation case:
writing or changing a case file, explaining an existing one, or running an
example. Building the code is covered by `neko-top-build-test`; adding a new
objective, mapping or constraint type is covered by `neko-top-extend`.

## Ground truth

Read these before advising. If this skill and the files disagree, the files
win and this skill should be updated.

- `documentation/pages/user_guide/configuration.md`: the overall case-file
  structure and the `optimization.solver` options (`mma`,
  `steepest_descent`, checkpointing and restart).
- `documentation/pages/user_guide/design_types.md`: the `design` object
  (`brinkman`, `simple`), `initial_distribution` and domain options.
- `documentation/pages/user_guide/mapping_cascade.md`: the `mapping` list of
  a design. The order in the file is the order of execution.
- `documentation/pages/user_guide/objectives_and_constraints.md`: every
  objective and constraint, their keys and time windows.
- `documentation/pages/user_guide/simulation_components.md`: the `steady`
  simulation component used by steady problems.
- `documentation/pages/user_guide/examples.md`: how `run.sh` and the
  `examples/` folder work.
- The factory files list the accepted `type` strings in a `KNOWN_TYPES`
  array (`MAPPING_KNOWN_TYPES` in the mapping factory):
  `sources/design/design_factory.f90`,
  `sources/mapping_functions/mapping_fctry.f90`,
  `sources/problem/objectives/objective_factory.f90`,
  `sources/problem/constraints/constraint_factory.f90`,
  `sources/optimizer/optimizer_factory.f90`.

## Structure of a case file

A case file is one JSON file with two top-level blocks next to `version`:

- `case`: an ordinary Neko case (mesh, fluid, scalar, time, numerics,
  boundary conditions, simulation components, point zones). Neko-TOP also
  reads an `adjoint_fluid` block here (see `examples/rugby_ball/`).
  For this part defer to Neko: read `$NEKO_DIR/AGENTS.md` and use its
  `neko-simulation-setup` skill if it exists. Do not restate Neko's options.
- `optimization`: read only by Neko-TOP.
  - `design`: `type`, optional `mapping` list, `initial_distribution`,
    `domain`. Point zones named here are defined in `case.point_zones`.
  - `solver`: `type` (`mma` or `steepest_descent`), `max_iterations`, and the
    optimiser's own object (for example `solver.mma`). `steepest_descent`
    handles unconstrained problems only.
  - `objectives`: a list; several are combined as a weighted sum
    (`weight`).
  - `constraints`: a list, handled by MMA.

## Workflow

1. Start from an existing example rather than from scratch. Read
   `documentation/pages/user_guide/examples.md`, then the example's
   `readme.md`.
   `examples/rugby_ball/rugby_ball.case` is a compact steady Brinkman case
   with a PDE filter and RAMP mapping; `examples/unsteady_mixer/` has
   unsteady cases. Ask the user which is closest when unclear. A new
   example is a new folder: copy the sibling's `CMakeLists.txt` or
   `examples/CMakeListsTemplate.txt`, which lists the driver types (for the
   `topopt` driver: `set(DRIVER_TYPE "topopt")` and `build_example(...)`),
   add `add_subdirectory(${EXAMPLES_DIR}/<name>)` to `examples/CMakeLists.txt`,
   and do not copy the built `neko` file (gitignored) from the sibling.
2. Ask for missing physics (Reynolds number, boundary zones, volume limit,
   mesh) instead of guessing, and state every assumption made.
3. Change only what the user asked for. Keep `type` strings exactly as
   listed in the factory files; an unknown type stops the run with an
   error naming the known ones.
4. Steady versus unsteady: a `steady` simulation component belongs to
   steady problems only; an unsteady problem that declares it stops at setup
   (`simulation_components.md`). Objective time windows
   (`start_time`, `end_time`) only apply to unsteady problems.
5. Over-integration: `dealias_forcing` and `dealias_sensitivity` of an
   objective must be equal, and default to `case.numerics.dealias`
   (`objectives_and_constraints.md`).
6. Meshes: examples with a `prepare.sh` generate their own mesh with it
   (Neko's `genmeshbox`); `run.sh` also links the `data/` and `data_local/`
   folders. `.nmsh` meshes are linked, not copied.
7. Pretty-format the JSON and name the case after its folder. Case files are
   read leniently: some files in the repository fail `python3 -m json.tool`
   (`//` comments in `tests/` cases, a trailing comma in one example). Write
   strict JSON anyway, and judge validity by a short run.

## Validation

The repository ships no JSON schema for the `optimization` block. Check a
case by reading the factory files and the user-guide pages above. Neko's
schemas, if its checkout has them (`$NEKO_DIR/doc/schemas/`), cover only the
`case` block. The real validation is a short run (next section).

## Running

- Build first (`neko-top-build-test`). `run.sh` needs `rsync` (it stages and
  collects files with it; without it `prepare.sh` is not staged, so an
  example that generates its mesh fails on the missing mesh) and `python3`
  (the `prepare.sh` of the rugby-ball examples). It rebuilds the `Examples`
  target (every example) only if `build/` exists, with no job limit; on a
  machine with little memory build it beforehand (`cmake --build build
  --target Examples --parallel <N>`, see `neko-top-build-test`).
- `./run.sh <name>`: `<name>` is a folder under `examples/` (runs every case
  file in it), or `<folder>/<case-file-stem>`; a bare case-file name matches
  only files directly in `examples/`. A name that matches nothing stops the
  script with exit status 1 before anything is built or run, and the message
  suggests `<folder>/<case-file-stem>` names that would match. `./run.sh -h`
  lists the `.case` files under `examples/`.
- `-p N` (or `NPROCS=N`) sets the MPI ranks, `-r` reruns an example that
  has results, `--dry-run` prepares without running. The ranks only reach
  the `mpirun` branch of `scripts/functions.sh` (`run`); where `srun`
  exists it is used instead. Without `-p`, `mpirun` gets one rank per listed
  GPU (`CUDA_VISIBLE_DEVICES`) or else per physical core of the machine:
  pass `-p` for a small case. `run.sh` never sets OpenMP threads: if Neko
  was built with OpenMP, a local run takes `OMP_NUM_THREADS` from the
  environment, and a submitted job whatever its job script in
  `scripts/jobscripts/<CLUSTER>/` sets (some export it from
  `--cpus-per-task`, overriding the environment).
- The `topopt` driver (`sources/drivers/topopt.f90`) takes the case file as
  its first argument and stops with `Missing parameter file` without one.
  Examples select it with `DRIVER_TYPE "topopt"` in their `CMakeLists.txt`.
  If a run stops with `Type steady does not exist for simulation component`,
  the plain Neko driver ran: the example is not registered in
  `examples/CMakeLists.txt` (or `build/` was missing), so `run.sh` fell back
  to `$NEKO_DIR/bin/neko`.
- For a quick check, shorten the case (`case.time.end_time`,
  `optimization.solver.max_iterations`) before running the full one.

### Reading the outcome

- `run.sh` ends with a status table, one line per example, and exits 1 if
  any line is `Error:`. `Error:` means `logs/<name>/error.log` is not empty:
  any text a rank writes to stderr counts, harmless warnings included, and
  the output then stays in `logs/<name>/` (`logs/<folder>/<case>/` when a
  folder has several case files) instead of moving to `results/<name>/`.
  Read that `error.log` first; the table also prints its error message.
- `run.sh` exits 37 without a table when `error.log` holds a recoverable
  error (`RECOVERABLE_LIST` in `scripts/functions.sh`, e.g. the optimiser's
  runtime limit); on Slurm the job is then requeued. The message is in that
  `error.log`.
- `Complete:` printed while queueing means `results/<name>/` already existed
  and the example was skipped. A rerun over existing results needs `-r`.
- A completed run: `Complete:` in the status table, exit 0, empty
  `output.log` and `error.log` in `logs/<name>/`, and in `results/<name>/`
  the Neko log `<case>.log` ending in `Normal end.` (what `status.sh`
  tests), `optimization_data.csv` with one row per optimiser iteration
  (iteration 0 is the initial design), each `.nek5000` series in a
  subfolder, and `output.log` with the `Starting iteration N` lines.

## Completion checks

- Every `type` is in a `KNOWN_TYPES` list and the file is valid JSON.
- A shortened run reached `Complete:` as described above, with the changed
  option visible in its results (for example `optimization_data.csv`).
- Say clearly which of these were not run and why.
