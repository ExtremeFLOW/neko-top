#!/bin/bash
set -e # Exit with non-zero exit code if anything fails
# ============================================================================ #
# Print the help message
function help() {
    echo -e "Usage: $0 [options]"
    echo -e "Options:"
    echo -e "\t-h, --help        Show this help message and exit"
    echo -e "\t-t, --tests       Build with tests enabled and default the build"
    echo -e "\t                  type to Testing; it does not itself run the"
    echo -e "\t                  suite (see 'ctest --test-dir build')"
    echo -e "\t    --test-neko   Run the Neko tests after the installation"
    echo -e "\t-c, --clean       Clean the build directory before compiling"
    echo -e "\t    --clean-neko  Also clean, reconfigure and rebuild Neko"
    echo -e "\t                  (implies --clean)"
    echo -e "\t-q, --quiet       Suppress output"
    echo -e "\t-d, --device      Device type to compile for: CPU (default),"
    echo -e "\t                  CUDA or HIP"
    echo -e "\t    --openmp      Build Neko with OpenMP (default: off). Neko-TOP"
    echo -e "\t                  uses OpenMP if the Neko it finds does"
    echo -e "\t-j, --jobs N      Number of parallel build jobs (default: no"
    echo -e "\t                  limit)"
    echo -e "\t-e, --examples    Build the examples"
    echo -e "\t    --docs        Build the documentation"
    echo -e ""
    echo -e "The options can also be set with environment variables, which"
    echo -e "fall back to the defaults when unset or empty: NEKO_TOP_TEST,"
    echo -e "NEKO_TEST, NEKO_TOP_CLEAN, NEKO_CLEAN, NEKO_TOP_QUIET,"
    echo -e "NEKO_TOP_DEVICE_TYPE, NEKO_OPENMP, NEKO_TOP_BUILD_JOBS,"
    echo -e "NEKO_TOP_EXAMPLES and NEKO_TOP_DOCS."
    echo -e ""
    echo -e "Compilation and setup of Neko-TOP, this script will install all"
    echo -e "the dependencies and compile the Neko-TOP code."
    echo -e ""
    echo -e "Environment Variables:"
    echo -e "\tNEKO_DIR          The directory where Neko is installed"
    echo -e "\tJSON_FORTRAN_DIR  The directory where JSON-Fortran is installed"
    echo -e "\tADIOS2_DIR        The directory where ADIOS2 is installed"
    echo -e "\tNEKO_ADIOS2_EXTRA_LINK_FLAGS  Extra flags for Neko's ADIOS2 link"
    echo -e "\tNEK5000_DIR       The directory where Nek5000 is installed"
    echo -e "\tPFUNIT_DIR        The directory where PFUnit is installed"
    echo -e "\tGSLIB_DIR         The directory where GSLIB is installed"
    echo -e "\tCUDA_DIR          The directory where CUDA is installed"
    echo -e "\tCUDA_ARCH         CUDA architecture (required for --device CUDA, e.g. 80)"
    echo -e "\tHIP_DIR           The directory where HIP is installed"
    echo -e "\tBLAS_DIR          The directory where BLAS is installed"
    echo -e "\tCMAKE_VARIABLES   Additional variables to pass to CMake"
    echo -e "\tNEKO_CONFIG_FLAGS Additional features to pass to neko configure"
    echo -e "\tCMAKE_BUILD_TYPE  Neko-TOP build type: Debug, Testing or"
    echo -e "\t                  Release (default Release, Testing with -t)"
    echo -e "\tNEKO_FCFLAGS      Override Fortran flags for Neko's own configure"
    echo -e "\tNEKO_CFLAGS       Override C flags for Neko's own configure"
    echo -e "\tNEKO_CXXFLAGS     Override C++ flags for Neko's own configure"
    echo -e "\tPYTHON_BIN        Python for the ADIOS2 bindings (default"
    echo -e "\t                  python3, else python)"
    echo -e "\tADIOS2_ENABLE_SST     Build ADIOS2's SST engine (default ON)"
    echo -e "\tADIOS2_ENABLE_PYTHON  Build ADIOS2's Python bindings (default ON)"
    echo -e "\tADIOS2_ENABLE_HDF5    Build ADIOS2's HDF5 engine (default OFF)"
    echo -e "\tADIOS2_CXXFLAGS       Extra C++ flags for the ADIOS2 build"
}

# ============================================================================ #
# Set main directories

export CURRENT_DIR=$(pwd)
export MAIN_DIR=$(dirname $(realpath $0))
export EXTERNAL_DIR="$MAIN_DIR/external"

# ============================================================================ #
# Parse the options

# Load the environment files.
source $MAIN_DIR/config/dependency-versions.env
[ -f $MAIN_DIR/prepare.env ] && source $MAIN_DIR/prepare.env

# Assign default values to the options
DEVICE_TYPE=${NEKO_TOP_DEVICE_TYPE:-"CPU"}
CLEAN=${NEKO_TOP_CLEAN:-false}
QUIET=${NEKO_TOP_QUIET:-false}
TEST=${NEKO_TOP_TEST:-OFF}
DOCS=${NEKO_TOP_DOCS:-OFF}
EXAMPLES=${NEKO_TOP_EXAMPLES:-OFF}
BUILD_JOBS=${NEKO_TOP_BUILD_JOBS:-""}

NEKO_CLEAN=${NEKO_CLEAN:-false}
NEKO_TEST=${NEKO_TEST:-OFF}
NEKO_OPENMP=${NEKO_OPENMP:-false}


# List possible options
OPTIONS=help,tests,clean,clean-neko,test-neko,quiet,device:,docs,examples,jobs:,openmp
OPT=h,t,c,q,d:,e,j:

# Parse the inputs for options
PARSED=$(getopt --options=$OPT --longoptions=$OPTIONS --name "$0" -- "$@")
eval set -- "$PARSED"

# Loop through the options and set the variables
while true; do
    case "$1" in
    "-h" | "--help") help && exit ;;                  # Print help
    "-t" | "--tests") TEST="ON" && shift ;;            # Build the tests
    "-c" | "--clean") CLEAN=true && shift ;;          # Clean compilation
    "-q" | "--quiet") QUIET=true && shift ;;          # Suppress output
    "-d" | "--device") DEVICE_TYPE="$2" && shift 2 ;; # Device type
    "-e" | "--examples") EXAMPLES="ON" && shift ;;    # Build the examples
    "-j" | "--jobs") BUILD_JOBS="$2" && shift 2 ;;    # Number of build jobs

    # Purely long settings
    "--docs") DOCS="ON" && shift ;;             # Build the documentation
    "--clean-neko") NEKO_CLEAN=true && shift ;; # Clean Neko
    "--test-neko") NEKO_TEST="true" && shift ;; # Test Neko
    "--openmp") NEKO_OPENMP=true && shift ;;    # Build Neko with OpenMP

    # End of options
    "--") shift && break ;;
    esac
done

# Set Dependent Variables
[ "$NEKO_CLEAN" == true ] && CLEAN=true

export TEST CLEAN NEKO_CLEAN QUIET DEVICE_TYPE NEKO_TEST NEKO_OPENMP BUILD_JOBS

# Check for valid settings

if [[ -n "$BUILD_JOBS" && ! "$BUILD_JOBS" =~ ^[1-9][0-9]*$ ]]; then
    echo >&2 "Invalid number of jobs: $BUILD_JOBS"
    exit 1
fi

if [[ "$TEST" == "ON" || "$NEKO_TEST" == "true" ]]; then
    export PFUNIT_DIR=${PFUNIT_DIR:-"pfunit"}
fi

# ============================================================================ #
# Execute the preparation script if it exists and prepare the environment

printf "=%.0s" {1..80} && printf "\n"
printf "Preparing environment.\n"

source $MAIN_DIR/scripts/dependencies.sh

# Define standard compilers if they are not defined as environment variables
if [ -z "$CC" ]; then export CC=$(which mpicc); else export CC; fi
if [ -z "$CXX" ]; then export CXX=$(which mpicxx); else export CXX; fi
if [ -z "$FC" ]; then export FC=$(which mpifort); else export FC; fi
if [ -z "$MPIFC" ]; then export MPIFC=$(which mpif90); else export MPIFC; fi
if [ -z "$MPICC" ]; then export MPICC=$(which mpicc); else export MPICC; fi
if [ -z "$MPICXX" ]; then export MPICXX=$(which mpicxx); else export MPICXX; fi

# Device specific compilers
if [ "$DEVICE_TYPE" == "CUDA" ]; then
    if [ -z "$NVCC" ]; then export NVCC=$(which nvcc); else export NVCC; fi
    if [ -z "$CUDA_ARCH" ]; then echo >&2 "CUDA_ARCH is not set."; exit 1; fi
elif [ "$DEVICE_TYPE" == "HIP" ]; then
    if [ -z "$HIPCC" ]; then export HIPCC=$(which hipcc); else export HIPCC; fi
fi

# Everything past this point should be general across all setups.
# ============================================================================ #
# Install dependencies (See scripts/dependencies.sh for details)

printf "=%.0s" {1..80} && printf "\n"
printf "Setting up external dependencies\n"

check_system_dependencies          # Check for system dependencies.
find_json_fortran                  # Re-defines the JSON_FORTRAN_DIR variable.
find_adios2                        # Re-defines the ADIOS2_DIR variable.
find_hdf5                          # Re-defines the HDF5_DIR variable.
find_neko --build                  # Re-defines the NEKO_DIR variable.
[ "$TEST" == "ON" ] && find_pfunit # Re-defines the PFUNIT_DIR variable.

# Done setting up external dependencies
# ============================================================================ #
# Compile the Neko-TOP and example codes.

printf "=%.0s" {1..80} && printf "\n"
printf "Compiling the example codes and Neko-TOP\n"

# Clean the build directory if the clean flag is set
[ "$CLEAN" == true ] && rm -fr $MAIN_DIR/build

# Enable desired features
CMAKE_VARIABLES=()
CMAKE_VARIABLES+=("-DBUILD_DOCS=$DOCS")
CMAKE_VARIABLES+=("-DBUILD_TESTING=$TEST")
CMAKE_VARIABLES+=("-DBUILD_EXAMPLES=$EXAMPLES")

# Enable conditional cmake settings
if [ -n "$CMAKE_BUILD_TYPE" ]; then
    CMAKE_VARIABLES+=("-DCMAKE_BUILD_TYPE=$CMAKE_BUILD_TYPE")
elif [ "$TEST" == "ON" ]; then
    CMAKE_VARIABLES+=("-DCMAKE_BUILD_TYPE=Testing")
fi

# Run the cmake command to configure the build
cmake -B $MAIN_DIR/build -S $MAIN_DIR "${CMAKE_VARIABLES[@]}"

# Clean the build directory if the clean flag is set
cmake --build $MAIN_DIR/build --parallel $BUILD_JOBS

# ============================================================================ #
# Print the status of the build

printf "=%.0s" {1..80} && printf "\n"
printf "Neko-TOP Installation Complete\n"
printf "=%.0s" {1..80} && printf "\n"
printf "Neko installed to:\n"
printf "\t$NEKO_DIR\n"
printf "Supported features:\n"
printf "\tMPI:           YES\n"
printf "\tDevice:        $DEVICE_TYPE\n"
printf "\tOpenMP:        " \
    && grep -q '^HAVE_OPENMP:INTERNAL=TRUE$' "$MAIN_DIR/build/CMakeCache.txt" \
        2>/dev/null \
    && printf "YES\n" || printf "NO\n"
printf "\tTests:         " && [[ "$TEST" == "ON" ]] && printf "YES\n" || printf "NO\n"
printf "\tExamples:      " && [[ "$EXAMPLES" == "ON" ]] && printf "YES\n" || printf "NO\n"
printf "\tDocumentation: " && [[ "$DOCS" == "ON" ]] && printf "YES\n" || printf "NO\n"
printf "\tADIOS2:        " \
    && grep -q '^HAVE_ADIOS2:INTERNAL=TRUE$' "$MAIN_DIR/build/CMakeCache.txt" \
        2>/dev/null \
    && printf "YES\n" || printf "NO\n"
printf "\tHDF5:          " \
    && grep -q '^HAVE_HDF5:INTERNAL=TRUE$' "$MAIN_DIR/build/CMakeCache.txt" \
        2>/dev/null \
    && printf "YES\n" || printf "NO\n"
printf "=%.0s" {1..80} && printf "\n"
