# Python tools for working with Neko-TOP {#python}
\tableofcontents

The Python scripts of Neko-TOP are kept in `scripts/python`. The VTKHDF tools
are described first; the other scripts are listed under
\ref python_other. The packages the scripts use are listed in
`scripts/python/requirements.txt`.

## VTKHDF tools {#vtkhdf_tools}

Neko and Neko-TOP can write field output in the VTKHDF format, which ParaView
opens directly. The script `scripts/python/vtkhdf_tools.py` helps with the
chores around that output:

- `info`: see what a file holds and how much disk space it uses.
- `extract`: save a single time step as a file of its own.
- `split`: cut a long run into chunks that are easier to transfer.
- `merge`: join the output of a restarted run into one file.

The tool needs Python 3.10 or newer with `h5py` and `numpy`:

```shell
pip install -r scripts/python/requirements.txt
```

The examples below are run from the Neko-TOP root directory, for an output
named `field` in the folder `results`. Every command has a `--help` that lists
all of its options.

### The output files {#vtkhdf_files}

A VTKHDF output consists of two parts that belong together:

- `field_0.vtkhdf`: the file you open in ParaView. It is small and holds the
  mesh and the list of time steps.
- `field_0.data/`: a folder with one file per time step, holding the field
  data.

Always copy, move or delete the two together: ParaView cannot show the data
without the folder next to the file.

The number in the name is the output step the run started at. A run started
from the beginning writes `field_0.vtkhdf`. If it is restarted from output
step 5, the restarted run writes a new pair, `field_5.vtkhdf` and
`field_5.data/`. Use [merge](@ref vtkhdf_merge) to join them into one.

### Inspect a file: info {#vtkhdf_info}

```shell
python3 scripts/python/vtkhdf_tools.py info results/field_0.vtkhdf
```

Prints the number of time steps and their time range, the size of the mesh,
the fields with their type, and the disk space used by the file and its data
folder. It also lists time steps whose data files are missing, and the
smallest chunk size `split --max-size` accepts.

### Save one time step: extract {#vtkhdf_extract}

Writes one time step as a standalone file that needs no data folder, which is
handy for fetching a single snapshot from a cluster.

```shell
# The last time step
python3 scripts/python/vtkhdf_tools.py extract results/field_0.vtkhdf --step -1
# The time step closest to t = 2.4, velocity only
python3 scripts/python/vtkhdf_tools.py extract results/field_0.vtkhdf --time 2.4 -f Velocity
```

- `--step S` picks a time step by its index, counted from 0. Negative values
  count from the end: `-1` is the last step.
- `--time T` picks the time step closest to time `T`. If two steps are equally
  close, the tool asks you to choose one with `--step`.
- `-f FIELD ...` keeps only the named fields (default: all). `info` lists the
  field names.
- `-o OUT` sets the output file. By default it is written next to the input,
  as `results/field_0_step_<s>.vtkhdf` for step `s`.

### Split a run into chunks: split {#vtkhdf_split}

Cuts a run into chunks of consecutive time steps that can be transferred and
opened on their own, for example to stay within a quota or to fetch only part
of a long run. Each chunk holds its own copy of the mesh but no field data,
so splitting is quick and needs little extra disk space.

Choose one way to cut:

```shell
# 50 time steps per chunk
python3 scripts/python/vtkhdf_tools.py split results/field_0.vtkhdf --steps-per-chunk 50
# One chunk per 10 time units: t in [0, 10), [10, 20), ...
python3 scripts/python/vtkhdf_tools.py split results/field_0.vtkhdf --time-window 10
# As many time steps as fit in 40 GiB per chunk
python3 scripts/python/vtkhdf_tools.py split results/field_0.vtkhdf --max-size 40G
```

Each chunk is written next to the input as `field_0_steps_<a>-<b>.vtkhdf`,
holding steps `a` to `b` with their original times. Next to it,
`field_0_steps_<a>-<b>.files` lists everything the chunk needs. After the list
of chunks, the tool shows how to send one by passing its list to rsync:

```shell
rsync -a --files-from=results/field_0_steps_000-049.files results/ HOST:DEST/
```

On the receiving side, open the chunk's `.vtkhdf` file in ParaView as usual.

- The chunks use the data files of the original run: keep the original until
  the chunks have been transferred.
- `--max-size` takes sizes such as `40G`, `512M` or `233.5 MiB`, all in powers
  of 1024. `info` prints the smallest size that works.
- `--time-window` needs times that increase from one step to the next.
- `--dry-run` shows the chunks without writing anything.

### Merge restarted runs: merge {#vtkhdf_merge}

When a run is restarted, Neko starts a new output file at the restart step, so
the output ends up spread over several files. `merge` joins them into one file
and one data folder, which look like a run that was never restarted.

```shell
# All results/field_<number>.vtkhdf files
python3 scripts/python/vtkhdf_tools.py merge results/field
# Or name the files yourself, in any order
python3 scripts/python/vtkhdf_tools.py merge results/field_0.vtkhdf results/field_5.vtkhdf
```

Both write `results/field.vtkhdf` and `results/field.data/`; `-o` chooses
another name or folder. Given `results/field`, the tool takes every file named
`field_<number>.vtkhdf` in `results/`. It does not pick up `field.vtkhdf`, nor
chunks or single steps made by `split` and `extract`.

**Which time steps are kept.** A restart replaces everything from its first
step on, so where the files overlap, the latest restart wins. For example, if
`field_0.vtkhdf` holds steps 0-8 and the restart `field_5.vtkhdf` holds steps
5-10, the merged file has steps 0-4 from the first run and 5-10 from the
restart: 11 steps, none repeated. Steps in the merged file are numbered from 0.

Steps of an earlier run that come after a restart are dropped even when the
restart did not reach them, for example when the restarted run stopped early,
so merge runs once they have finished. The tool warns when this happens, when
no file has some of the steps, and when a restart's time does not match the
step it replaces, which suggests the file names are off.

**Disk space.** The merged data folder links to the data files of the inputs
instead of copying them, so merging is quick and needs no extra space beyond a
copy of the mesh. If the output is on a different file system than the inputs,
the files are copied instead; the plan the tool prints says which will happen.
Do not edit files in the merged data folder: as they are linked, that also
changes the originals.

**Deleting the inputs.** With `--delete-inputs`, the input files and their data
folders are deleted once the merged output has been written and checked. The
merged output keeps all the data it uses; the steps it dropped are deleted with
the inputs. A data folder that also holds other files is kept and reported.

A typical end of a restarted run on a cluster:

```shell
# Check the plan first
python3 scripts/python/vtkhdf_tools.py merge results/field --delete-inputs --dry-run
# Merge, delete the inputs, and send the result to your own machine
python3 scripts/python/vtkhdf_tools.py merge results/field --delete-inputs
rsync -a results/field.vtkhdf results/field.data HOST:DEST/
```

- All inputs need the same mesh, partitioning and fields: a run restarted on a
  different number of MPI ranks cannot be merged.
- `--overwrite` replaces the output of an earlier merge, data folder included.
  It never replaces a run's own data folder.
- `--dry-run` shows the plan, and what `--delete-inputs` would delete, without
  writing or deleting anything.
- Chunks made by `split` from an input stop working once that input is
  deleted.
- Files named on the command line must be named `<name>_<number>.vtkhdf`.

### Good to know {#vtkhdf_notes}

- The input file always comes first, right after the command name.
- Existing files are only replaced with `--overwrite`, and never the input or
  the files it depends on.
- A failed or interrupted command leaves no half-written output behind.
- Errors are printed as a single line and the command exits with a non-zero
  status, so the tool can be used in job scripts.

## Other scripts {#python_other}

Every script has a `--help` that lists its options. They are run from the
Neko-TOP root directory.

- `scripts/python/animate_state.py` loads a ParaView state on the data in a
  directory and exports all frames as images. The state is either a `.pvsm`
  file, such as those in `visualisation/`, or the name `design_evolution`,
  which runs `scripts/paraview/mixer/design_evolution.py`. It has to be run with
  `pvpython`, see \ref paraview. Usage:
  `pvpython scripts/python/animate_state.py STATE DATA_DIR [options]`.
  `STATE` and `DATA_DIR` must come before any option.
- `scripts/python/gif_maker.py INPUT_FOLDER [OUTPUT_FOLDER]` assembles numbered
  `png` or `jpg` frames in a folder, such as the output of `animate_state.py`,
  into GIF files. `--fps`, `--quality`, `--colors`, `--pattern` and
  `--resolution` control the result. It needs `Pillow`.
- `scripts/python/status_export.py` executes the notebook
  `scripts/notebooks/status.ipynb` and exports it as markdown, with the images
  stored in a folder of their own. `--notebook`, `--output` and `--timeout` set
  the notebook, the markdown file and the time allowed per cell.
- `scripts/python/remove_attribute.py FILE ATTRIBUTE [--h5path PATH]` removes
  an attribute from an HDF5 file, either at the given path or wherever it is
  found in the file.
- `scripts/python/scaling_plot.py` plots the results of a scaling example (see
  `scripts/scaling.sh`) found under `results/lumi`. The example name and the
  title of the plot are set at the top of the script.

The Python package `nekotop` in `scripts/modules` provides the class `Probes`,
which reads the probe output of a Neko simulation.
