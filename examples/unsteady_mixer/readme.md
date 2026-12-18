# Unsteady mixer {#unsteady-mixer}

Topology optimisation of a static mixer in unsteady flow, on the same
Brinkman-mapped duct as [Static mixer](@ref static-mixers). The cases are
those of the LHC3 use case for LUMI-G: the same problem at Reynolds numbers
from 200 to 10 000, once with checkpoint state recovery and once with POD
state recovery.

The cases were set up on 18 December 2026 and replace the earlier
`mma`, `mma_small`, `steep` and `steep_small` folders. **None of them has been
run in this form.** The checkpoint cases at order 3 keep the mesh, order, time
step and node count of the checkpoint pilot; everything else is new.

## Layout

```
examples/unsteady_mixer/
    checkpoint/           steady.case, transient.case and the two pilot cases,
                          with the user.f90 that all cases share
    POD/
        steady/           one folder per POD case: the case file and the
        transient/        run.sh that launches Neko-TOP with the POD driver
        turbulent/
        turbulent_7500/
        turbulent_10000/
        pilot/            the POD pilot (a small case in a duct of its own)
scripts/jobscripts/LUMI-G/unsteady_mixer/
    checkpoint/           default.sh, and one script per pilot case
    POD/                  default.sh, and pilot/default.sh
```

A POD case needs a folder of its own, because it is started by a `run.sh` in
its folder and Neko-TOP's `run.sh` treats a folder with such a script as one
example. The checkpoint cases have none and share a folder.

## Cases

| Example | Re = Pe | State recovery | Order | Time step | RAMP `f_max` |
| --- | --- | --- | --- | --- | --- |
| `unsteady_mixer/checkpoint/steady` | 200 | checkpoint, `n_memory` 1800 | 3 | 1e-4 | 2500 |
| `unsteady_mixer/checkpoint/transient` | 1000 | checkpoint, `n_memory` 1800 | 3 | 1e-4 | 500 |
| `unsteady_mixer/POD/steady` | 200 | POD, `i_stream` 250 | 3 | 1e-4 | 2500 |
| `unsteady_mixer/POD/transient` | 1000 | POD, `i_stream` 250 | 3 | 1e-4 | 500 |
| `unsteady_mixer/POD/turbulent` | 5000 | POD, `i_stream` 400 | 5 | 6e-5 | 100 |
| `unsteady_mixer/POD/turbulent_7500` | 7500 | POD, `i_stream` 400 | 5 | 6e-5 | 66.67 |
| `unsteady_mixer/POD/turbulent_10000` | 10 000 | POD, `i_stream` 400 | 5 | 6e-5 | 50 |

"Steady", "transient" and "turbulent" name the flow regime that is expected at
that Reynolds number. Every case is an unsteady optimisation with state
recovery.

Common to all seven:

- **Domain and mesh:** the 4 x 1 x 1 duct, `mixer_256x64x64.nmsh` from
  `data_local/static_mixer/`, end time 12, time order 3, no dealiasing.
- **Design:** PDE filter with radius 0.015625 (the element size), then RAMP
  with `q` 8. `f_max` is chosen so that Re times `f_max` is 500 000.
- **Objectives:** scalar mixing with weight 10, viscous and Brinkman
  dissipation with weight 1 each. All three are averaged over the time from
  8 to 12.
- **Optimiser:** steepest descent, 200 iterations, largest move limit 0.2,
  `stop_design_change` 0.01. The optimiser saves its state every 2
  iterations and may overwrite an earlier file.
- **Over-integration:** off, in the flow solver (`case.numerics.dealias`),
  in the Brinkman term (`optimization.design.dealias`) and in the Brinkman
  dissipation objective (`dealias_forcing`, `dealias_sensitivity`).
- **POD cases:** 4 modes, batches of 10 snapshots, no mode files written.
- **Solvers:** as in the earlier mixer cases. The order 5 cases use the
  coarsening schedule `[ 3, 1 ]` for the pressure preconditioner where the
  order 3 cases use `[ 2, 1 ]`.

The point zones are masks: a zone selects the grid points inside it. The
objective zone runs to x = 6.5 although the duct ends at x = 4, so that the
points on the outlet face are included.

## Running on LUMI-G

```sh
./run.sh --submit LUMI-G unsteady_mixer/checkpoint/steady
./run.sh --submit LUMI-G unsteady_mixer/POD/steady
```

The example name is the job name and the name of the folders in `logs/` and
`results/`.

| | Checkpoint cases | POD cases |
| --- | --- | --- |
| Job script | `checkpoint/default.sh` | `POD/default.sh` |
| Nodes | 16 | 16 |
| Tasks per node | 8 Neko ranks with 6 threads | 8 Neko ranks and 48 Python ranks, 1 thread each |
| Wall time | 48 h | 48 h |
| Needs | the mesh in `data_local` | the mesh, a build with ADIOS2 and the Python environment of the POD driver |

- The wall time equals `max_runtime` in the case files. The optimiser stops
  before it, the job is requeued and the next part resumes from the optimiser
  checkpoint.
- Both job scripts set `NEKO_GS_COMM=MPIGPU` and make it read-only for the
  job. Neko's log must report "Device MPI" for the gather-scatter.
- Both print the commits of Neko-TOP and Neko to `output.log` when a part of
  the job starts.
- A POD case is launched by `examples/low_Re_2nodes/run.sh`, which the
  `run.sh` of the case calls with its case file.

## Shared user code

All seven cases use `checkpoint/user.f90` (inflow profile, scalar initial and
boundary values). The POD folders have no copy: their `CMakeLists.txt` names
that file, and the executable is built into each folder with the examples
(`./setup.sh -e`, or the `Examples` target that `run.sh` builds). Without a
built executable a POD folder holds no source for `makeneko` to compile, so
build the examples before submitting.

## Pilots

- \subpage unsteady-mixer-checkpoint-pilot : the two `pilot_*` cases in
  `checkpoint/`, short runs of the earlier production case with a large
  `n_memory`.
- [Low-Re POD, pilot](@ref low-re-pod-pilot) in `POD/pilot/`: a short POD run
  in a smaller duct, which checks the coupled launch and the restart.

## GPU-only velocity solver

All cases set the velocity solver to `fused_cg`:

```json
"velocity_solver": {
    "type": "fused_cg",
    "preconditioner": { "type": "jacobi" },
    ...
}
```

`fused_cg` is implemented only for the CUDA and HIP backends and has no CPU
fallback, so a CPU build stops at once during fluid setup:

```
*** ERROR: FusedCG only supported for CUDA/HIP ***
```

For a CPU run, change the velocity solver type to `cg` in a working copy of
the case file instead.
