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
2. CMake
5. A C compiler
6. A C++ compiler
7. A MPI library
8. A BLAS/LAPACK library
9. Autotools
10. PKG-Config
11. rsync (used by `run.sh`)
12. Python 3 (used by the `prepare.sh` mesh scripts of some examples and
    tests)

### External libraries {#installation-external}

The external libraries are required to be present for the compilation of
Neko-TOP. However, these can be compiled and installed by the `setup.sh` script
if they are not already present on the system. The external libraries are:

1. Neko
2. JSON-Fortran (Required by Neko)
3. GSLib (Required by Neko)
4. ADIOS2 (optional; required for POD state recovery, see
   [below](@ref installation-pod))
5. Nek5000 (optional)
6. PFUnit (optional)
7. CUDA (optional)

## Quick-start compilation {#installation-quick}

To compile the library and all external dependencies, the user can run the
`setup.sh` script. This script will download and compile all dependencies and
the Neko-TOP library. The script will also compile all the advanced examples and
run the unit tests if desired.

```sh
git clone https://github.com/ExtremeFlow/Neko-TOP.git neko-top
cd neko-top
./setup.sh
```

### Setup script {#installation-setup}

The `setup.sh` script is an automated setup of Neko-TOP along with Neko and other
dependencies. The script relies in a number of environment variables, which can
be used to modify the behaviour of the system and allow the user to specify
custom install locations for the given dependencies.

| Variable                       | Description                                                              | Default                 |
| ------------------------------ | ------------------------------------------------------------------------ | ----------------------- |
| `NEKO_DIR`                     | Location of the Neko library.                                            | external/neko           |
| `JSON_FORTRAN_DIR`             | JSON-Fortran library, required dependency of Neko.                       | external/json-fortran   |
| `ADIOS2_DIR`                   | ADIOS2 installation; setting it enables ADIOS2 and POD state recovery.   | -                       |
| `ADIOS2_VERSION`               | ADIOS2 release to build, set in `config/dependency-versions.env`.        | 2.10.1                  |
| `ADIOS2_ENABLE_PYTHON`         | Build the ADIOS2 Python bindings (`ON` or `OFF`).                        | ON                      |
| `ADIOS2_ENABLE_SST`            | Build the SST engine the POD streams use (`ON` or `OFF`).                | ON                      |
| `ADIOS2_ENABLE_HDF5`           | Build ADIOS2's HDF5 engine, which the POD streams do not use.            | OFF                     |
| `ADIOS2_CXXFLAGS`              | Extra C++ flags for the ADIOS2 build, for instance `-include cstdint`.   | -                       |
| `NEKO_ADIOS2_EXTRA_LINK_FLAGS` | Extra toolchain flags needed only when linking Neko's ADIOS2 C++ bridge. | -                       |
| `PYTHON_BIN`                   | Python interpreter used to build ADIOS2 and to run the POD driver.       | `python3`, else `python`|
| `NEK5000_DIR`                  | Nek5000, primarily used for meshing and for GSLib.                       | external/Nek5000        |
| `PFUNIT_DIR`                   | Unit testing library used in Neko.                                       | -                       |
| `CUDA_DIR`                     | Location of the CUDA library folders, needed for Nvidia GPU support.     | -                       |
| `CUDA_ARCH`                    | CUDA architecture for GPU builds (for example `80` for sm_80).           | Required for CUDA       |
| `CMAKE_BUILD_TYPE`             | Neko-TOP's build type: `Debug`, `Testing` or `Release`.                  | Release (`-t`: Testing) |
| `NEKO_FCFLAGS`                 | Override Fortran flags `configure` builds Neko with.                     | -                       |
| `NEKO_CFLAGS`                  | Override C flags `configure` builds Neko with.                           | -                       |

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
`Testing`, on GNU); it does not turn compiler warnings into errors. Warnings
are compiled in for `Debug` and `Testing` but are not fatal unless
`-DCMAKE_COMPILE_WARNING_AS_ERROR=ON` (CMake 3.24 or newer) is also passed,
e.g. via `CMAKE_VARIABLES` — see the [contributing guide](@ref contributing).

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
of Neko-TOP. This preparation script will also be loaded by the `run.sh` script,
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
   `setup.sh` reads `prepare.env`, and so does `run.sh`. `ADIOS2_DIR` has to be
   in the environment of every `setup.sh` call, and so belongs there and not in
   the interactive shell only. If it is missing, `setup.sh` configures Neko-TOP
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
     `NEKO_DIR`, or with `--clean-neko`), it is configured with `--with-adios2=<prefix>`, and the
     ADIOS2 C++ libraries that `adios2-config --cxx-libs` lists, with
     `-lstdc++`, are passed in `LIBS`. A Neko that is already configured and
     installed is used as it is, and must have been built with ADIOS2.
   - Neko-TOP and, with `-e`, the examples are configured and built against it.
     CMake stops if Neko was built without ADIOS2.

   \note The ADIOS2, Neko and Neko-TOP builds were each done with these options
   given by hand; this route through `setup.sh` as a whole has not been run end
   to end.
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
libraries in `LIBS` (see the note below).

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

