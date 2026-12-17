# Installation {#installation}
\tableofcontents

Neko-TOP is an extension of the Neko library, and as such it requires the Neko
library to be installed. The Neko library also has a number
of dependencies, such as the JSON-Fortran library, which is used for reading and
writing JSON files, and the PFUnit library, which is used for unit testing.

Here we provide a brief overview of the dependencies and how to compile the
library. For more detailed information, please see the documentation for the
individual libraries. In particular, the Neko library has a detailed
documentation on how to compile and install the library, with support for
various accelerators. [Neko homepage](https://neko.cfd).


## Dependencies

We group the dependencies into two categories: system dependencies and external
libraries. The system dependencies are the dependencies that are required to
compile the Neko library and the Neko-TOP library. The external libraries are
the libraries that are required to run the examples and the tests.

### System dependencies

The system dependencies are the dependencies that are required to compile the
Neko library and the Neko-TOP library. The system dependencies are:

1. A Fortran 2008 compliant compiler
2. CMake 3.21 or newer
3. Make and Git
4. A C compiler
5. A C++ compiler
6. An MPI library with the Fortran 2008 module (`mpi_f08`), and, for a build
   with OpenMP (`--openmp`), an OpenMP capable Fortran compiler
7. A BLAS/LAPACK library
8. Autotools (`aclocal`, `autoconf` and `automake`, used to build Neko)
9. PKG-Config
10. rsync (used by `run.sh`)
11. wget (used by `setup.sh` to download ParMETIS)
12. Python 3 (used by the `prepare.sh` mesh scripts of some examples and
    tests)

`setup.sh`, `run.sh` and `mesh.sh` check for the tools in items 2, 3, 8 and 9 and
for the MPI compiler wrappers (`MPIFC`, `MPICC` and `MPICXX`, which default to
`mpif90` or `mpifort`, `mpicc` and `mpicxx`), and stop with a list of the
missing ones.

### External libraries {#installation-external}

The external libraries are required to be present for the compilation of
Neko-TOP. However, most of these can be compiled and installed by the
`setup.sh` script if they are not already present on the system. They are placed
in the `external` folder of Neko-TOP unless the variable of the library, see
\ref installation-setup, points elsewhere. The external libraries are:

1. Neko
2. JSON-Fortran (Required by Neko and Neko-TOP)
3. ParMETIS (built for Neko by `setup.sh`)
4. HDF5 with Fortran bindings and MPI support (Neko-TOP's HDF5 output is
   disabled if CMake does not find it; `setup.sh` handles it when `HDF5_ROOT`
   is set, see below)
5. ADIOS2 (optional; required for POD state recovery, see
   [below](@ref installation-pod))
6. GSLib (optional, used by Neko; handled when `GSLIB_DIR` is set)
7. Nek5000 (optional, only used for meshing; handled when `NEK5000_DIR` is set)
8. PFUnit (optional, only for the tests, handled with `-t`)
9. CUDA or HIP (optional)

## Quick-start compilation {#installation-quick}

To compile the library and all external dependencies, the user can run the
`setup.sh` script. This script will download and compile the dependencies it
handles and the Neko-TOP library. Optionally it also compiles the examples
(`-e`) and the tests (`-t`); it does not run the tests, see
\ref installation-options.

```sh
git clone https://github.com/ExtremeFlow/Neko-TOP.git neko-top
cd neko-top
./setup.sh
```

### Setup script options {#installation-options}

`./setup.sh -h` prints the options of the script:

| Option                | Description                                                                   |
| --------------------- | ----------------------------------------------------------------------------- |
| `-t`, `--tests`       | Build the tests and default the build type to `Testing`. Does not run them.   |
| `--test-neko`         | Run `make check` of Neko after it is built.                                   |
| `-c`, `--clean`       | Remove Neko-TOP's `build/` directory before compiling.                        |
| `--clean-neko`        | Also clean, reconfigure and rebuild Neko (implies `--clean`).                 |
| `-q`, `--quiet`       | Suppress output.                                                              |
| `-d`, `--device TYPE` | Device backend to build for: `CPU` (default), `CUDA` or `HIP`.                |
| `--openmp`            | Configure Neko with OpenMP (`--enable-openmp`). Off by default.               |
| `-j`, `--jobs N`      | Number of parallel build jobs.                                                |
| `-e`, `--examples`    | Build the examples.                                                           |
| `--docs`              | Build the documentation.                                                      |

Each option can also be set with an environment variable:

| Option                | Variable               | Values (default)                      |
| --------------------- | ---------------------- | ------------------------------------- |
| `-t`, `--tests`       | `NEKO_TOP_TEST`        | `ON` or `OFF` (`OFF`)                 |
| `--test-neko`         | `NEKO_TEST`            | `true` runs the Neko tests (`OFF`)    |
| `-c`, `--clean`       | `NEKO_TOP_CLEAN`       | `true` or `false` (`false`)           |
| `--clean-neko`        | `NEKO_CLEAN`           | `true` or `false` (`false`)           |
| `-q`, `--quiet`       | `NEKO_TOP_QUIET`       | `true` or `false` (`false`)           |
| `-d`, `--device TYPE` | `NEKO_TOP_DEVICE_TYPE` | `CPU`, `CUDA` or `HIP` (`CPU`)        |
| `--openmp`            | `NEKO_OPENMP`          | `true` or `false` (`false`)           |
| `-j`, `--jobs N`      | `NEKO_TOP_BUILD_JOBS`  | A positive integer (empty: no limit)  |
| `-e`, `--examples`    | `NEKO_TOP_EXAMPLES`    | `ON` or `OFF` (`OFF`)                 |
| `--docs`              | `NEKO_TOP_DOCS`        | `ON` or `OFF` (`OFF`)                 |

`setup.sh` settles each setting in the following order, where a later step
overrides an earlier one:

1. The default in the table.
2. The variable, if it is set and not empty in the shell that calls `setup.sh`.
3. The variable as assigned in `prepare.env`, which is loaded before the
   variables are read.
4. The option on the command line. `-d` and `-j` replace the value. The other
   options can only turn a setting on, so a setting turned on in step 2 or 3
   is turned off by removing the variable, not on the command line.

The values are compared as written, so use the spelling in the table:
`NEKO_TOP_TEST=true`, for example, is not taken as `-t`, so `setup.sh` neither
looks for pFUnit nor defaults the build type to `Testing`.

The tests are run with `ctest --test-dir build` once Neko-TOP is built with `-t`.

### Setup script {#installation-setup}

The `setup.sh` script is an automated setup of Neko-TOP along with Neko and other
dependencies. The script relies in a number of environment variables, which can
be used to modify the behaviour of the system and allow the user to specify
custom install locations for the given dependencies. A relative path is taken
relative to the `external` folder of Neko-TOP.

| Variable            | Description                                                              | Default                 |
| ------------------- | ------------------------------------------------------------------------ | ----------------------- |
| `NEKO_DIR`          | Location of the Neko library.                                            | external/neko           |
| `JSON_FORTRAN_DIR`  | JSON-Fortran library, required dependency of Neko.                       | external/json-fortran   |
| `HDF5_ROOT`         | Install prefix of a parallel HDF5 with Fortran bindings (`HDF5_DIR` is accepted as an older spelling). Neko is configured with HDF5 only if this is set. | -                       |
| `ADIOS2_DIR`                   | ADIOS2 installation; setting it enables ADIOS2 and POD state recovery.   | -                       |
| `ADIOS2_VERSION`               | ADIOS2 release to build, set in `config/dependency-versions.env`.        | 2.10.1                  |
| `ADIOS2_ENABLE_PYTHON`         | Build the ADIOS2 Python bindings (`ON` or `OFF`).                        | ON                      |
| `ADIOS2_ENABLE_SST`            | Build the SST engine the POD streams use (`ON` or `OFF`).                | ON                      |
| `ADIOS2_ENABLE_HDF5`           | Build ADIOS2's HDF5 engine, which the POD streams do not use.            | OFF                     |
| `ADIOS2_CXXFLAGS`              | Extra C++ flags for the ADIOS2 build, for instance `-include cstdint`.   | -                       |
| `NEKO_ADIOS2_EXTRA_LINK_FLAGS` | Extra toolchain flags needed only when linking Neko's ADIOS2 C++ bridge. | -                       |
| `PYTHON_BIN`                   | Python interpreter used to build ADIOS2 and to run the POD driver.       | `python3`, else `python`|
| `GSLIB_DIR`         | GSLib, optional dependency of Neko.                                      | -                       |
| `PARMETIS_DIR`      | ParMETIS, built for Neko if no `libparmetis.a` is found there.           | external/parmetis       |
| `NEK5000_DIR`       | Nek5000, only used for meshing (`mesh.sh`).                              | - (`mesh.sh`: external/Nek5000) |
| `PFUNIT_DIR`        | Unit testing library used in Neko. Defaults to `pfunit` with `-t` or `--test-neko`. | -                       |
| `CUDA_DIR`          | Location of the CUDA library folders, needed for `-d CUDA`.              | -                       |
| `CUDA_ARCH`         | CUDA architecture for GPU builds (for example `80` for sm_80).           | Required for CUDA       |
| `NEKO_CUDA_ARCH`    | Complete architecture flag passed to Neko's `configure` as `CUDA_ARCH` (for example `-arch=sm_80`). Takes precedence over `CUDA_ARCH` for Neko, but `setup.sh` still requires `CUDA_ARCH` to be set. | -                       |
| `HIP_DIR`           | Location of HIP, needed for `-d HIP`.                                    | -                       |
| `BLAS_DIR`          | BLAS library passed to Neko's `configure`.                               | -                       |
| `NEKO_CONFIG_FLAGS` | Additional flags passed to Neko's `configure`.                           | -                       |
| `CMAKE_BUILD_TYPE`  | Neko-TOP's build type: `Debug`, `Testing` or `Release`.                  | Release (`-t`: Testing) |
| `NEKO_FCFLAGS`      | Override Fortran flags `configure` builds Neko with.                     | -                       |
| `NEKO_CFLAGS`       | Override C flags `configure` builds Neko with.                           | -                       |
| `NEKO_HIPCC_FLAGS`  | Override the HIP compiler flags `configure` builds Neko with.            | -                       |
| `NEKO_CUDA_CFLAGS`  | Override the CUDA flags `configure` builds Neko with.                    | -                       |

`./setup.sh` stops if the device type of an existing Neko installation (the
`backend` of its `neko.pc`) does not match the one requested with `-d`. When
`NEKO_DIR` is a Neko source tree, that is it contains `configure.ac`, `setup.sh`
builds and installs Neko in place, configuring it first if it has no `Makefile`
(or with `--clean-neko`); see below for already configured trees.

OpenMP is opt-in and is enabled in Neko: `--openmp` adds `--enable-openmp` to
Neko's `configure`. Neko-TOP has no switch of its own. It uses OpenMP if, and
only if, the Neko it finds was built with it, which CMake reads from the OpenMP
flag in the `Cflags` of `neko.pc` and reports as `OpenMP (through Neko)` when
configuring. OpenMP flags given to Neko only through `NEKO_FCFLAGS` or
`NEKO_CFLAGS` do not reach `neko.pc`, so Neko-TOP does not see them; with the
Cray compiler and a GPU target module the executables then fail to link with
`undefined reference to '__tgt_unregister_lib'`. Request OpenMP with
`--openmp` instead. As for the device type, `./setup.sh --openmp` stops if an
existing Neko installation was built without OpenMP; add `--clean-neko` to
reconfigure and rebuild it. Without `--openmp` an existing Neko is used as it
is, with or without OpenMP. `run.sh`, `tests/test.sh` and `ctest` use one
thread per rank unless `OMP_NUM_THREADS` is set.

When Neko-TOP is configured with CMake directly rather than through `setup.sh`,
an installation found under `NEKO_DIR` or `JSON_FORTRAN_DIR`, including their
`external/` defaults, takes precedence over any matching package on
`PKG_CONFIG_PATH`. Passing `-DNEKO_DIR=` or `-DJSON_FORTRAN_DIR=` (an empty
value) hands that lookup back to `PKG_CONFIG_PATH`. CMake caches the result of
the lookup, so changing either variable in an existing build directory requires
reconfiguring with `cmake --fresh` (CMake 3.24 or newer) or starting from an
empty build directory.

`CMAKE_BUILD_TYPE` only selects the optimisation/debug-symbol flags
(`-O3 -funroll-loops` for `Release`, `-g -Og` for `Debug`, `-g -O2` for
`Testing`, on GNU); it does not turn compiler warnings into errors. The `-O3`
of `Release` and the `-g` of `Debug` are CMake's defaults for the build type
(`CMAKE_Fortran_FLAGS_RELEASE` and `CMAKE_Fortran_FLAGS_DEBUG`), so setting
either variable replaces them. Warnings are compiled in for `Debug` and `Testing` but are not fatal unless
`-DCMAKE_COMPILE_WARNING_AS_ERROR=ON` (CMake 3.24 or newer) is also passed,
e.g. by configuring with `cmake -B build -S . -DCMAKE_COMPILE_WARNING_AS_ERROR=ON`
directly — see the [contributing guide](@ref contributing). Note that
`setup.sh` only passes on the options listed above: although its `--help`
mentions `CMAKE_VARIABLES`, the script overwrites that variable before calling
CMake (`setup.sh`, the line `CMAKE_VARIABLES=()`), so a value set in the
environment is ignored.

`NEKO_FCFLAGS`/`NEKO_CFLAGS` only take effect while Neko is actually being
configured. An already-configured Neko tree (an existing `$NEKO_DIR/Makefile`)
is reused as-is with its existing flags; pass `--clean-neko` to reconfigure it
with new ones. Note that `--clean-neko` also wipes Neko-TOP's own `build/`
directory.

By default every build step of `setup.sh` (Neko-TOP, Neko and any dependency
it builds) runs with as many parallel jobs as the build tool chooses, which can
exhaust the memory of a small machine. `-j N` (or `--jobs N`) limits each of
them to `N` jobs, for example `./setup.sh -t -j 4`.

These can be defined either on the command line by the user or in a
`prepare.env` file which is loaded by the setup script if it exists in the root
of Neko-TOP. `prepare.env` is loaded before these variables are read, so a
value it assigns overrides the one from the shell. This preparation script will also be loaded by the `run.sh` script,
so it is possible to define environment variables for the execution of the
examples as well. The prepare script provide a convenient way to use module
systems such as `spack` or similar to activate environments and such before
compilation.

An example of a `prepare.env` file is shown below:

```bash
#!/bin/bash
module load cuda/10.1

export CUDA_DIR=$CUDA_HOME
export CUDA_ARCH=80
export NEKO_DIR=$HOME/neko
```

For CUDA builds, `CUDA_ARCH` must be explicitly specified before running
`setup.sh` (for example `export CUDA_ARCH=80`).

Additional examples of the preparation script for specific systems can be seen
in the section on clusters: \subpage clusters.

### ADIOS2 and Python for POD state recovery {#installation-pod}

POD state recovery (see [Unsteady simulations](@ref unsteady_pod)) streams data
between Neko-TOP and a Python program through ADIOS2. It needs, on top of the
rest of the installation:

- Neko built with ADIOS2, and Neko-TOP built against that Neko;
- ADIOS2 with MPI, the SST engine and the Python bindings;
- a Python environment holding `numpy`, `mpi4py`, `pySEMTools` and, optionally,
  `h5py`.

Three pieces have to agree on one MPI library and one Python interpreter:
`mpi4py`, the ADIOS2 Python bindings and the MPI that launches Neko-TOP. The
order of the build therefore matters. The steps below use a Python `venv` made
first; the run scripts use the interpreter named by `PYTHON_BIN`, else the first
`python3` (then `python`) on the `PATH`:

1. **Select the MPI library and its compiler wrappers** that will build and
   launch everything, for example with `module load` on a cluster. Every
   following step uses the same wrappers (`MPICC`, `MPICXX`, `MPIFC`).
2. **Create and activate a `venv`** with the interpreter the launch will use:
   `python3 -m venv /path/to/pod-venv` and `source /path/to/pod-venv/bin/activate`.
   The interpreter needs its development headers (`Python.h`, in a package such
   as `python3-dev`), which the build of `mpi4py` and of the ADIOS2 bindings
   both need. Put the `source` line in your `prepare.env`, next to the
   `ADIOS2_DIR` line of step 4, so that `setup.sh`, `run.sh` and the batch jobs
   all use the same environment.
3. **Install the Python packages** with the file that pins them:
   ```sh
   MPICC=mpicc python -m pip install --no-cache-dir \
       -r scripts/python/requirements-pod.txt
   ```
   Use the wrapper of your MPI for `MPICC` (`cc` on a Cray). The file builds
   `mpi4py` from source (`--no-binary`), because a binary wheel assumes its own
   MPI library, and installs `pySEMTools` from GitHub at a pinned commit, so the
   step needs `git` and network access. `mpi4py` has to be there before ADIOS2 is
   built: with MPI on, which `setup.sh` selects, ADIOS2's configure fails if
   `mpi4py` is not installed in that interpreter. The pinned `numpy` needs
   Python 3.12 or newer. On Python 3.10 or 3.11, replace the `numpy` line with
   `numpy>=2,<3`, as the header of the file explains; that combination has not
   been run. For the optional mode output in `vtkhdf` format on several Python
   ranks, `h5py` has to be built with MPI; the file gives the command.
4. **Build ADIOS2, Neko and Neko-TOP** with `setup.sh`, in the shell of steps 1
   and 2. Put the ADIOS2 prefix in `prepare.env`, with the `source` line of
   step 2:
   ```sh
   export ADIOS2_DIR=adios2        # a relative value means external/adios2
   ```
   and run
   ```sh
   ./setup.sh -e
   ```
   `ADIOS2_DIR` has to be in the environment of every `setup.sh` call, and so
   belongs in `prepare.env` (see \ref installation-setup) and not in the
   interactive shell only. If it is missing, `setup.sh` configures Neko-TOP
   without POD state recovery: the CMake output says `ADIOS2_DIR not set; ADIOS2
   support disabled.`, its summary shows `ADIOS2: Disabled (ADIOS2_DIR not
   set)`, the closing summary of `setup.sh` shows `ADIOS2: NO`, and a case
   with `"type": "pod"` stops at start-up with the message `POD state recovery
   requires ADIOS2`. A build directory configured with ADIOS2 is configured
   again without it.

   With `ADIOS2_DIR` set, `setup.sh` does the following, in this order, before
   it builds Neko-TOP (see [below](@ref installation-adios2) for the options):

   - A relative `ADIOS2_DIR` is taken under `external/` of Neko-TOP.
   - If the prefix holds `bin/adios2-config`, that ADIOS2 is used as it is; its
     Python bindings must then match the `venv`. Otherwise, a prefix that exists
     and cannot be written to is an error, and in any other case ADIOS2 is built
     and installed into the prefix: the release `ADIOS2_VERSION` is cloned
     there first if the directory is missing or empty (a non-empty directory
     without `adios2-config` is taken to hold the ADIOS2 source).
   - The prefix is put on `PATH`, `PKG_CONFIG_PATH` and `LD_LIBRARY_PATH`, and
     the Python bindings on `PYTHONPATH`, for the rest of that `setup.sh` run.
   - When Neko is built (see `find_neko` in `scripts/dependencies.sh`:
     `configure` runs only if there is no `configure` or no `Makefile` in
     `NEKO_DIR`, or with `--clean-neko`), it is configured with
     `--with-adios2=<prefix>`, and the ADIOS2 C++ libraries that `adios2-config --cxx-libs` lists, with
     `-lstdc++`, are passed in `LIBS`. A Neko that is already configured and
     installed is used as it is, and must have been built with ADIOS2.
   - Neko-TOP and, with `-e`, the examples are configured and built against it.
     CMake stops if Neko was built without ADIOS2.

5. **Check the Python side** before the first launch. The run scripts of the POD
   examples do this themselves before every launch, and stop with one `Error:`
   line per problem; to run the check by hand, from the root of Neko-TOP, with
   the `venv` active:
   ```sh
   python scripts/python/validate_mpmd_runtime.py
   ```
   The script does not read `prepare.env`. For an ADIOS2 prefix other than
   `external/adios2`, run `source prepare.env` first, or set `ADIOS2_DIR` for
   the command.
   The script takes the ADIOS2 prefix from `ADIOS2_DIR` (a relative value under
   `external/`; if the variable is unset, `external/adios2` when it exists),
   puts `lib` and `lib64` of the prefix on `LD_LIBRARY_PATH` and their
   `python<X.Y>/site-packages` on `PYTHONPATH`, and restarts itself once to make
   them take effect, so the command works in a shell in which neither is set.
   It prints the versions and locations of Python, `numpy`, `mpi4py` (and the MPI
   library it is linked with), the ADIOS2 bindings, `pySEMTools` and `h5py`, and
   imports the driver modules. The exit status is 0 if the driver can run, and 1
   with one `Error:` line per problem otherwise; `-v` adds the tracebacks. It does
   not check that the MPI library it reports is the one the launcher uses, so
   compare it with `mpirun --version` or the loaded module, nor that ADIOS2 was
   built with the SST engine.

If the Python environment or the MPI toolchain changes after ADIOS2 has been
built, rebuild from ADIOS2 onward so that `mpi4py`, ADIOS2, Neko and Neko-TOP
agree again.

#### What `setup.sh` does for ADIOS2 {#installation-adios2}

When `ADIOS2_DIR` is set, `setup.sh` builds ADIOS2 at the release in
`ADIOS2_VERSION` (the file `config/dependency-versions.env`), with MPI, the SST
engine and the Python bindings switched on, and without the Fortran bindings.
It takes the interpreter from `PYTHON_BIN`, else `python3`, else `python`, and
the compilers from `MPICC` and `MPICXX`. The variables of the table
[above](@ref installation-setup) change what is built:

- `ADIOS2_ENABLE_PYTHON` and `ADIOS2_ENABLE_SST` (both `ON`) switch the bindings
  and the SST engine. The POD driver needs both.
- `ADIOS2_ENABLE_HDF5` is `OFF`. With `ON` ADIOS2's HDF5 engine is built against
  the HDF5 that `setup.sh` finds; the POD streams use SST only.
- `ADIOS2_CXXFLAGS` is passed as the C++ flags of the ADIOS2 build. ADIOS2 2.10.1
  does not compile with GCC 15 as it is, because its bundled `yaml-cpp` misses an
  include; `ADIOS2_CXXFLAGS="-include cstdint"` fixes that without changing the
  source. That is the only compiler for which this was tried.

\note The streaming code belongs to Neko, not to Neko-TOP: the data streamer
(`src/io/data_streamer.F90`, `src/io/nek_adios2.cpp`) and the split of
`MPI_COMM_WORLD` that an ADIOS2 build of Neko performs at start-up
(`src/comm/comm.F90`). `setup.sh` clones the Neko branch named by
`NEKO_VERSION` (`neko-top` by default) if there is no Neko in `NEKO_DIR`. The
Neko this documentation was checked against, a recent development version,
contains both; whether a given release of Neko does has not been checked.

\warning Neko has to be built with ADIOS2 too. Neko compiles its streaming code
into `libneko.a` only if its `configure` found ADIOS2, and a Neko-TOP built for
POD against a Neko without it builds and then hangs at run time. CMake therefore
stops at configure if `ADIOS2_DIR` is set and the Neko it links was built
without ADIOS2, and tells you to rebuild Neko (`./setup.sh --clean-neko`, with
`ADIOS2_DIR` set) or to unset `ADIOS2_DIR`. A Neko you configured yourself
needs `--with-adios2=<ADIOS2 prefix>` in its `configure` call and the ADIOS2 C++
libraries in `LIBS` (see the note below). In `src/io/nek_adios2.cpp` of that
Neko, `adios2_initialize_` has to take the stream-open time-out as a pointer
(`const int *timeout_seconds`), not by value; see
[Troubleshooting](@ref pod_troubleshooting).

\note The ADIOS2 C++ libraries have to follow `libneko.a` on the link line, which
`setup.sh` takes care of (it asks `adios2-config`, and adds `-lstdc++`). Add to
`NEKO_ADIOS2_EXTRA_LINK_FLAGS` only another flag your toolchain needs if the
link step still reports undefined C++ runtime symbols; for non-GNU compilers
that is the equivalent of `-lstdc++`. It is read only while Neko is being
configured, so apply a change with `./setup.sh --clean-neko`.

The ADIOS2 Python bindings are installed under the prefix, in
`$ADIOS2_DIR/lib/python<X.Y>/site-packages` (`lib64` for a prefix from a module
system), for the Python version of the `venv`. `setup.sh`, the run scripts and
the validator of step 5 add that directory to `PYTHONPATH`, and the ADIOS2 `lib`
directories to `LD_LIBRARY_PATH`, inside their own processes only; neither
variable is set in your shell or in the `venv`. Bindings found in
`lib/python<X.Y>/site-packages` of the Neko-TOP directory, outside the prefix,
are still used when the prefix has none, and the run scripts and the validator
print a notice; rebuilding ADIOS2 with `setup.sh` puts them under the prefix.

The CMake summary has an `ADIOS2:` line, and `setup.sh` reports whether ADIOS2
was enabled after it has configured Neko-TOP.


### Notes on linking against CUDA on WSL.

Look through the following documentations:

1. https://learn.microsoft.com/en-us/windows/ai/directml/gpu-cuda-in-wsl
2. https://docs.nvidia.com/cuda/wsl-user-guide/index.html#getting-started-with-cuda-on-wsl
3. https://developer.nvidia.com/cuda-downloads?target_os=Linux&target_arch=x86_64&Distribution=WSL-Ubuntu&target_version=2.0&target_type=deb_local

Link 1 is the microsoft description of getting started with WSL 2. Link 2 is the
NVidia guideline to how to correctly use WSL and CUDA together. Link 3 is the
link to download instructions for CUDA toolkit and drivers to WSL. Remember to
update NVidia graphics drivers on the windows side as well.

## Installing Neko-TOP {#installation-install}

Once built, Neko-TOP can be installed to a prefix with

```sh
cmake --install build --prefix <prefix>
```

A CMake project of your own can then use it with `find_package(Neko-TOP)`,
which also provides the Neko-TOP drivers, see \subpage external_project.
