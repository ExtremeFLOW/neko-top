cd /scratch/project_465002946/LHC3
[ -e .venv_pod ] && mv .venv_pod .venv_pod_old     # set the hard-linked copy aside

# 1. Modules of the Neko build, and a new empty environment
export LUMI_PYTHON_ENV=$PWD/.venv_pod
source prepare.env             # nothing is activated: the folder does not exist yet
ml cray-python/3.11.7
python3 -m venv "$LUMI_PYTHON_ENV"
source "$LUMI_PYTHON_ENV/bin/activate"
python -m pip install --upgrade pip

# 2. numpy, mpi4py (compiled with the Cray wrapper) and pySEMTools
sed 's/^numpy==.*/numpy==2.4.6/' scripts/python/requirements-pod.txt > "$TMPDIR/requirements-pod.txt"
MPICC=cc python -m pip install --no-cache-dir -r "$TMPDIR/requirements-pod.txt"

# 3. h5py with MPI, against the parallel HDF5 that setup.sh built
CC=cc HDF5_MPI=ON HDF5_DIR=$PWD/external/hdf5 python -m pip install --no-cache-dir \
    --no-binary=h5py "h5py @ git+https://github.com/h5py/h5py.git@89154a7340e4f2ba02a9943582f19bd8fe5a19a8"

# 4. Check
python scripts/python/validate_mpmd_runtime.py
python -c "import h5py; print('h5py with MPI:', h5py.get_config().mpi)"
ldd $(python -c "import mpi4py, glob, os; print(glob.glob(os.path.dirname(mpi4py.__file__) + '/MPI*.so')[0])") | grep -E "mpi_cray|gtl"