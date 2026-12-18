# Checkpoint pilots of the unsteady mixer {#unsteady-mixer-checkpoint-pilot}

The two `pilot_*` cases of this folder, run on 17 December 2026. They were
the example `unsteady_mixer_pilot` until the mixer cases were reorganised.

Two short runs of the production LHC3 mixer case of that time
(`unsteady_mixer/mma/unsteady_200`, since removed; the pilot case files
hold its settings). They measure what the scale of the final
LHC3 runs depends on, before the runs are committed:

- the time per evaluation and its checkpoint I/O, with a large n_memory;
- the peak host memory per node, with the node nearly full of checkpoint
  states;
- the GPU memory per GCD, which Slurm does not record on LUMI;
- the checkpoint scratch on disk;
- on 8 nodes: how the step time and the memory change when each GCD gets
  twice the points.

Background: the report `checkpoint-compute-time` in the LHC3 reference
material, sections 3.2 (RAM) and 8 (recommendations 1 and 2).

## Cases

| Case | Nodes | n_memory | Iterations (evaluations) | Slurm time | h per evaluation | Node memory, GiB of 480 | Checkpoint scratch | Node hours |
|---|---|---|---|---|---|---|---|---|
| `pilot_16n_nmem1800` | 16 | 1 800 | 3 (4) | 12 h | 2.25 (2.22-2.27) | 380-405 | 0.78 TB, 69 files | about 146 |
| `pilot_8n_nmem750` | 8 | 750 | 2 (3) | 18 h | 3.4-4.7 | 324-415 | 1.83 TB, 162 files | 83-113 |

The expected values come from the report's cost model and the memory
measured on the production run; they are what the pilot checks. The
8-node ranges are wide on purpose:

- memory: from a base that stays the same per node (324-348 GiB) to one that
  doubles with the points per rank (367-415 GiB);
- time: from a step time that scales with the points per GCD to the power
  0.5 to the power 1.0.

The case files are the production case with four changes: `n_memory`,
`max_iterations`, `max_runtime` (equal to the Slurm time) and
`stop_design_change` 0, so that a run always does all its iterations. The
optimiser evaluates the starting design and then one design per iteration.

## Before submitting (on LUMI)

1. Copy the files into the LUMI checkout of Neko-TOP that holds
   `logs/unsteady_mixer/`:
   - this folder, as `examples/unsteady_mixer/checkpoint/`;
   - `scripts/jobscripts/LUMI-G/unsteady_mixer/checkpoint/` (one job script
     per pilot case).
2. Copy the production Neko binary into this folder, so the timings compare
   with production:

   ```sh
   cp logs/unsteady_mixer/mma/unsteady_200/neko examples/unsteady_mixer/checkpoint/neko
   ```

   Without it, the job builds a binary from `user.f90` with whatever Neko-TOP
   is installed. The job records the md5 sum of the binary it ran.
3. Check that `data_local/static_mixer/mixer_256x64x64.nmsh` exists.

## Submit

```sh
./run.sh --submit LUMI-G unsteady_mixer/checkpoint/pilot_16n_nmem1800
./run.sh --submit LUMI-G unsteady_mixer/checkpoint/pilot_8n_nmem750
```

The two jobs are independent. The checkpoint states are allocated and zeroed
when the run starts, so a value of n_memory that does not fit fails within
minutes. `sacct` then shows the state `OUT_OF_MEMORY`; lower `n_memory` in the
case file and resubmit.

## What is recorded

The job script is the production one plus tracking. Everything goes to
`pilot_metrics/`: in `results/unsteady_mixer/checkpoint/<case>/` after a clean
end, in the log folder otherwise.

| File | Content |
|---|---|
| `node_<host>.tsv` | Every 30 s on each node: memory in use, heap memory per NUMA domain, RSS of the Neko ranks, the job's memory cgroup, VRAM per GCD. On the first node also the checkpoint files (count and size), the iteration count and the size of the Neko log. MiB. The columns are listed at the top of `monitor.sh`. |
| `job_<id>_<restart>.tsv` | Job ID, nodes, case, n_memory, md5 of the Neko binary, RealMemory of a node. |
| `sacct_<id>.txt` | Slurm accounting of the job when the script ended (MaxRSS and others, GiB). |
| `monitor_<host>.err` | Errors of the sampler. Should be empty. |

Plus the usual `output.log`, `error.log` and the Neko log `<case>.log`.

## Reading the results

- **Peak memory per node.** In `sacct_<id>.txt`, the `.0` row: 8 x MaxRSS is
  an upper bound per node. The samples give the peak itself (largest value
  over all nodes):

  ```sh
  for c in mem_used anon neko_rss cgroup cgroup_max; do
      awk -F'\t' -v c=$c 'FNR == 1 {k = 0; for (i = 1; i <= NF; i++) if ($i == c) k = i; next}
          k && $k != "NA" && $k + 0 >= m + 0 {m = $k; f = FILENAME}
          END {printf "%-10s %s MiB  %s\n", c, (m == "" ? "NA" : m), f}' pilot_metrics/node_*.tsv
  done
  ```

  The base (everything but the checkpoint states) is the node peak minus
  the states: 337.5 GiB per node for `pilot_16n_nmem1800`, 281.3 GiB per node
  for `pilot_8n_nmem750`. On the production run it was 43-67 GiB per node.
- **GPU memory.** The same loop over the `gpu_card*` columns
  (`head -1 pilot_metrics/node_*.tsv` lists them).
- **Time per evaluation and its split.** Use the report's tools on the Neko
  log:

  ```sh
  tools/segments.sh <case>.log > segments/<case>.tsv
  python3 tools/analyse_segments.py segments "<case>=<label>" evaluations.csv
  ```

  For a quick look, the `iterations` column of the first node steps up at
  the end of each evaluation. The first evaluation includes the start-up;
  compare evaluations 2 onwards.
- **Checkpoint scratch.** The largest `ckpt` value on the first node.

## Caveats

- The runs start from the initial design, not from a design at iteration
  60-80 like production. The production step time has been stable over the
  iterations (standard deviation 2 %), so this should not matter.
- A job that crashes leaves its checkpoint files in `checkpoints/`
  (0.8-1.8 TB). Delete them by hand.
- Slurm, and the sampler, sample every 30 s and can miss a short spike.
  `cgroup_max` does not, where the system provides it. If the `cgroup`
  columns are NA, the sampler did not find the job's cgroup; use `mem_used`.
