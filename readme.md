# Neko-TOP (Topology Optimization in Neko)

[![Latest Release](https://img.shields.io/github/release/ExtremeFlow/Neko-TOP.svg?style=flat)](https://github.com/ExtremeFlow/Neko-TOP/releases)
[![DOI](https://zenodo.org/badge/748243004.svg)](https://doi.org/10.5281/zenodo.22961896)
[![Documentation](https://img.shields.io/badge/Documentation-gray?logo=github)](https://extremeflow.github.io/neko-top/)

The Neko-TOP library is an extension of the Neko library, which is a high-order
spectral element solver. The Neko-TOP library is designed to solve topology
optimization problems using an immersed boundary method. The library is written
in Fortran and is designed to be used in combination with the Neko library.

Details can be found in the documentation on github pages,
https://extremeflow.github.io/neko-top/.

## Dependencies

The Neko-TOP library is dependent on the following libraries:

- CMake 3.21 or higher.
- Fortran 2008  
    We assume gfortran, use `FC` environment variable to override.
- MPI: We tested with OpenMPI 3.1.
- [Neko](https://github.com/ExtremeFlow/Neko).
- [JSON-Fortran](https://github.com/jacobwilliams/json-fortran).
- [HDF5](https://www.hdfgroup.org/downloads/hdf5/).

Optionally we support the following libraries:

- pFUnit for unit testing. See the `tests` folder for more information.
- ADIOS2, with MPI, SST and its Python bindings, for POD state recovery.
- Device backend for GPU acceleration in Neko-TOP is provided through Neko.

## Quick-start compilation

To compile the library and all external dependencies, the user can run the
`setup.sh` script. This script will download and compile all dependencies and
the Neko-TOP library. The script will also compile all the advanced examples and
run the unit tests if desired.

```sh
git clone https://github.com/ExtremeFlow/Neko-TOP.git neko-top
cd neko-top
./setup.sh
```

For CUDA builds, `CUDA_ARCH` must be set explicitly before running setup, for
example:

```sh
export CUDA_ARCH=80
./setup.sh -d CUDA
```

## POD state recovery (ADIOS2 and Python)

The optional POD state recovery for unsteady problems streams snapshots to a
Python program through ADIOS2. It needs ADIOS2, Neko built with ADIOS2, and a
Python virtual environment with `mpi4py` built against the same MPI. The order
of the build matters; see the Installation page of the
[documentation](https://extremeflow.github.io/neko-top/) (the section on ADIOS2
and Python for POD state recovery) and `scripts/python/requirements-pod.txt`.
In short:

```sh
python3 -m venv /path/to/pod-venv && source /path/to/pod-venv/bin/activate
MPICC=mpicc python -m pip install -r scripts/python/requirements-pod.txt
echo 'source /path/to/pod-venv/bin/activate' >> prepare.env
echo 'export ADIOS2_DIR=adios2' >> prepare.env
./setup.sh -e
```

`ADIOS2_DIR` and the `source` line belong in `prepare.env`, which `setup.sh` and
`run.sh` read: a `setup.sh` run without `ADIOS2_DIR` configures Neko-TOP without
POD state recovery (the configure summary then shows `ADIOS2: Disabled`). The
run scripts of the POD examples check the Python side before every launch;
`python scripts/python/validate_mpmd_runtime.py` runs the same check by hand.

## Example execution

The run.sh script is the main driver for managing example execution. The run
script will construct a temporary folder system in `logs` for execution of any
example defined in the examples folder. The can then run a given example or list
of examples by invoking the run script with the name of the example as an
argument.

``` sh
./run.sh EXAMPLE_NAME
```

After successful execution of Neko, the results will be moved to the `results`
folder and the log folder will be cleaned.

Neko writes the flow and adjoint solves to `neko.log` and Neko-TOP writes the
optimization to `neko-top.log`, both in the run directory; see
[Running examples](documentation/pages/user_guide/examples.md) for the
variables that change this.

The `status.sh` script provide a simple way of probing the current status of an
example.
