#!/bin/bash

# ============================================================================ #
# Check system dependencies
function check_system_dependencies() {
    MISSING=()

    # Default the MPI wrappers as setup.sh does, since the other entry points
    # run this check without setting them.
    if [ -z "${MPIFC:-}" ]; then
        MPIFC=$(command -v mpif90 || command -v mpifort || true)
    fi
    if [ -z "${MPICC:-}" ]; then MPICC=$(command -v mpicc || true); fi
    if [ -z "${MPICXX:-}" ]; then MPICXX=$(command -v mpicxx || true); fi
    export MPIFC MPICC MPICXX

    if ! command -v cmake 2>&1 1>/dev/null; then MISSING+=("CMake"); fi
    if ! command -v make 2>&1 1>/dev/null; then MISSING+=("Make"); fi
    if ! command -v git 2>&1 1>/dev/null; then MISSING+=("Git"); fi
    if ! command -v aclocal 2>&1 1>/dev/null; then MISSING+=("Aclocal"); fi
    if ! command -v autoconf 2>&1 1>/dev/null; then MISSING+=("Autoconf"); fi
    if ! command -v automake 2>&1 1>/dev/null; then MISSING+=("Automake"); fi
    if ! command -v pkg-config 2>&1 1>/dev/null; then MISSING+=("Pkg-config"); fi
    [ -z "$MPICC" ] && MISSING+=("MPICC Environment Variable")
    [ -z "$MPICXX" ] && MISSING+=("MPICXX Environment Variable")
    [ -z "$MPIFC" ] && MISSING+=("MPIFC Environment Variable")

    if [ ! -z "$MISSING" ]; then
        printf "The following dependencies are not installed:\n" >&2
        for dep in "${MISSING[@]}"; do
            printf "  - $dep\n" >&2
        done
        exit 1
    fi

}

# Resolve the Python executable and export it for CMake/configure callers.
function find_python_executable() {
    local candidate
    local resolved_python
    local python_path

    if [ -n "${PYTHON_BIN:-}" ]; then
        if [ -x "${PYTHON_BIN}" ]; then
            if [[ "${PYTHON_BIN}" = /* ]]; then
                resolved_python="${PYTHON_BIN}"
            elif [[ "${PYTHON_BIN}" == */* ]]; then
                python_path=$(cd "$(dirname "${PYTHON_BIN}")" && pwd)
                resolved_python="${python_path}/$(basename "${PYTHON_BIN}")"
            else
                resolved_python=$(command -v "${PYTHON_BIN}")
            fi
            export PYTHON_EXECUTABLE="${resolved_python}"
            printf '%s\n' "${PYTHON_EXECUTABLE}"
            return 0
        elif command -v "${PYTHON_BIN}" >/dev/null 2>&1; then
            resolved_python=$(command -v "${PYTHON_BIN}")
            export PYTHON_EXECUTABLE="${resolved_python}"
            printf '%s\n' "${PYTHON_EXECUTABLE}"
            return 0
        fi

        error "PYTHON_BIN is set but not executable:"
        error "\t${PYTHON_BIN}"
        return 1
    fi

    for candidate in python3 python; do
        if command -v "${candidate}" >/dev/null 2>&1; then
            resolved_python=$(command -v "${candidate}")
            export PYTHON_EXECUTABLE="${resolved_python}"
            printf '%s\n' "${PYTHON_EXECUTABLE}"
            return 0
        fi
    done

    return 1
}

# ============================================================================ #
# Ensure JSON-Fortran is installed, if not install it.
function find_json_fortran() {
    check_environment

    # Determine the JSON-Fortran installation directory
    JSON_FORTRAN_DIR=${JSON_FORTRAN_DIR:-"json-fortran"}
    if [ "${JSON_FORTRAN_DIR:0:1}" != "/" ]; then
        JSON_FORTRAN_DIR="$EXTERNAL_DIR/$JSON_FORTRAN_DIR"
    fi

    # Ensure JSON-Fortran is installed, if not install it.
    JSON_FORTRAN_LIB=$(find $JSON_FORTRAN_DIR -type d -name 'lib*' \
        -exec test -f '{}'/libjsonfortran.so \; -print 2>/dev/null) || true
    if [[ ! -d "$JSON_FORTRAN_LIB" ]]; then

        # Clone JSON-Fortran from the repository if it does not exist.
        if [[ ! -d "$JSON_FORTRAN_DIR" || $(ls -A $JSON_FORTRAN_DIR | wc -l) -eq 0 ]]; then
            git clone --depth=1 --branch $JSON_FORTRAN_VERSION \
                https://github.com/jacobwilliams/json-fortran $JSON_FORTRAN_DIR
        fi

        # Install JSON-Fortran
        cmake -S $JSON_FORTRAN_DIR -B $JSON_FORTRAN_DIR/build \
            --install-prefix $JSON_FORTRAN_DIR \
            -Wno-dev \
            -DUSE_GNU_INSTALL_CONVENTION=ON \
            -DSKIP_DOC_GEN=ON

        cmake --build $JSON_FORTRAN_DIR/build --parallel $BUILD_JOBS
        cmake --install $JSON_FORTRAN_DIR/build
        rm -fr $JSON_FORTRAN_DIR/build
    fi

    # Add JSON-Fortran to the environment variables
    JSON_FORTRAN_LIB=$(find $JSON_FORTRAN_DIR -type d -name 'lib*' \
        -exec test -f '{}'/libjsonfortran.so \; -print 2>/dev/null) || true
    if [ ! -d "$JSON_FORTRAN_LIB" ]; then
        error "JSON-Fortran not found at:"
        error "\t$JSON_FORTRAN_DIR"
        error "Please set JSON_FORTRAN_DIR to the directory containing"
        error "the JSON-Fortran source code."
        error "You can download the source code from:"
        error "\thttps://github.com/jacobwilliams/json-fortran"
        exit 1
    fi

    # Setup environment variables
    export JSON_FORTRAN_DIR=$(realpath $JSON_FORTRAN_LIB/../)
    export PKG_CONFIG_PATH="$JSON_FORTRAN_LIB/pkgconfig:$PKG_CONFIG_PATH"
    export LD_LIBRARY_PATH="$JSON_FORTRAN_LIB:$LD_LIBRARY_PATH"
}

# ============================================================================ #
# Ensure Nek5000 is installed, if not install it.
function find_nek5000() {
    check_environment

    # Determine the Nek5000 installation directory
    if [ -z "$NEK5000_DIR" ]; then
        return
    elif [ "${NEK5000_DIR:0:1}" != "/" ]; then
        NEK5000_DIR="$EXTERNAL_DIR/$NEK5000_DIR"
    fi

    if [[ ! -d "$NEK5000_DIR" || $(ls -A $NEK5000_DIR | wc -l) -eq 0 ]]; then
        git clone --depth 1 --branch $NEK5000_VERSION \
            https://github.com/Nek5000/Nek5000.git $NEK5000_DIR
    fi
}

# ============================================================================ #
# Ensure GSLIB is installed, if not install it.
function find_gslib() {
    check_environment

    # Determine the GSLib installation directory
    if [ -z "$GSLIB_DIR" ]; then
        return
    elif [ "${GSLIB_DIR:0:1}" != "/" ]; then
        GSLIB_DIR="$EXTERNAL_DIR/$GSLIB_DIR"
    fi

    # Ensure GSLIB is installed, if not install it.
    GSLIB_LIB=$(find $GSLIB_DIR -type d -name 'lib*' \
        -exec test -f '{}/libgs.a' \; -print 2>/dev/null) || true
    if [ ! -d "$GSLIB_LIB" ]; then

        # Clone GSLIB from the repository if it does not exist.
        if [ ! -d "$GSLIB_DIR" ]; then
            git clone --depth 1 --branch master \
                https://github.com/nek5000/gslib.git $GSLIB_DIR
        fi

        # Install GSLIB
        echo "Building GSLIB"

        [ -z "$CURRENT_DIR" ] && CURRENT_DIR=$(pwd)
        cd $GSLIB_DIR

        make CC=$MPICC
        make install DESTDIR=.
        rm -fr build

        cd $CURRENT_DIR
        echo "GSLIB built"
    fi

    # Add GSLIB to the environment variables
    GSLIB_LIB=$(find $GSLIB_DIR -type d -name 'lib*' \
        -exec test -f '{}/libgs.a' \; -print 2>/dev/null) || true
    if [ ! -d "$GSLIB_LIB" ]; then
        error "GSLIB not found at:"
        error "\t$GSLIB_DIR"
        error "Please set GSLIB_DIR to the directory containing"
        error "the GSLIB source code."
        error "You can download the source code from:"
        error "\thttps://github.com/Nek5000/gslib"
        exit 1
    fi

    export GSLIB_DIR=$(realpath $GSLIB_LIB/../)
}

# ============================================================================ #
# Ensure PFUnit is installed, if not install it.
function find_pfunit() {
    check_environment

    # Determine the pFUnit installation directory
    if [ -z "$PFUNIT_DIR" ]; then
        return
    elif [ "${PFUNIT_DIR:0:1}" != "/" ]; then
        PFUNIT_DIR="$EXTERNAL_DIR/$PFUNIT_DIR"
    fi

    # Clone pFUnit from the repository if it does not exist.
    if [[ ! -d "$PFUNIT_DIR" || $(ls -A $PFUNIT_DIR | wc -l) -eq 0 ]]; then
        git clone --depth=1 --branch $PFUNIT_VERSION \
            https://github.com/Goddard-Fortran-Ecosystem/pFUnit.git $PFUNIT_DIR

        # Patch pFUnit to work with Neko
        [ -z "$CURRENT_DIR" ] && CURRENT_DIR=$(pwd)
        cd $PFUNIT_DIR
        cat >>pfunit_error_stop.patch <<_ACEOF
diff --git a/src/funit/FUnit.F90 b/src/funit/FUnit.F90
index 7df7b65..4f7dbf5 100644
--- a/src/funit/FUnit.F90
+++ b/src/funit/FUnit.F90
@@ -168,6 +168,6 @@ contains
 #if defined(PGI)
          call exit(-1)
 #else
-         stop '*** Encountered 1 or more failures/errors during testing. ***'
+         error stop '*** Encountered 1 or more failures/errors during testing. ***'
 #endif
       end if
_ACEOF
        if git apply --check pfunit_error_stop.patch 2>/dev/null; then
            git apply pfunit_error_stop.patch
        fi
        cd $CURRENT_DIR
    fi

    if [[ -z "$(find $PFUNIT_DIR -name libpfunit.a)" ]]; then
        cmake -B $PFUNIT_DIR/build -S $PFUNIT_DIR -Wno-dev \
            --install-prefix=$PFUNIT_DIR -DCMAKE_BUILD_TYPE=Release -DMPI=YES
        cmake --build $PFUNIT_DIR/build
        cmake --install $PFUNIT_DIR/build
    fi

    PFUNIT_LIB=$(find $PFUNIT_DIR -type d -name 'lib*' \
        -exec test -f '{}'/libpfunit.a \; -print 2>/dev/null) || true
    if [ -z "$PFUNIT_LIB" ]; then
        error "pFUnit not found at:"
        error "\t$PFUNIT_DIR"
        error "Please set PFUNIT_DIR to the directory containing"
        error "the pFUnit source code."
        error "You can download the source code from:"
        error "\thttps://github.com/Goddard-Fortran-Ecosystem/pFUnit.git"
        exit 1
    fi

    export PFUNIT_DIR=$(realpath $PFUNIT_LIB/../)
}

# ============================================================================ #
# Ensure HDF5 is installed, if not install it.
function find_hdf5() {

    check_environment

    # Determine the HDF5 installation directory. HDF5_ROOT is the name CMake
    # and the module systems use; HDF5_DIR is accepted as a legacy spelling.
    HDF5_ROOT=${HDF5_ROOT:-$HDF5_DIR}
    if [ -z "$HDF5_ROOT" ]; then
        return
    elif [ "${HDF5_ROOT:0:1}" != "/" ]; then
        HDF5_ROOT="$EXTERNAL_DIR/$HDF5_ROOT"
    fi

    # Ensure HDF5 is installed, if not install it.
    HDF5_LIB=$(find "$HDF5_ROOT" -type d -name 'lib*' \
        -exec test -f '{}'/libhdf5_fortran.so \; -print 2>/dev/null) || true
    if [[ ! -d "$HDF5_LIB" ]]; then

        # Never try to build into a read-only prefix, such as one provided by
        # a module system.
        if [[ -d "$HDF5_ROOT" && ! -w "$HDF5_ROOT" ]]; then
            error "HDF5 not found under the read-only prefix:"
            error "\t$HDF5_ROOT"
            error "It looks module-provided. Load a module that supplies the"
            error "Fortran bindings, or set HDF5_ROOT to a writable path to"
            error "have one built there."
            exit 1
        fi

        # Clone HDF5 from the repository if it does not exist.
        if [[ ! -d "$HDF5_ROOT" || $(ls -A $HDF5_ROOT | wc -l) -eq 0 ]]; then
            git clone --depth 1 --branch $HDF5_VERSION \
                https://github.com/HDFGroup/hdf5.git $HDF5_ROOT
        fi

        # Build and install HDF5
        cmake -B $HDF5_ROOT/build -S $HDF5_ROOT --install-prefix $HDF5_ROOT \
            -DCMAKE_BUILD_TYPE=Release \
            -DCMAKE_C_COMPILER=$MPICC -DCMAKE_CXX_COMPILER=$MPICXX \
            -DCMAKE_Fortran_COMPILER=$MPIFC -DHDF5_ENABLE_PARALLEL=ON \
            -DHDF5_BUILD_FORTRAN=ON -DHDF5_ENABLE_SZIP_SUPPORT:BOOL=OFF \
            -DHDF5_BUILD_TOOLS:BOOL=ON -DHDF5_BUILD_HL_LIB=OFF
        cmake --build $HDF5_ROOT/build/ --config Release --parallel $BUILD_JOBS
        cmake --install $HDF5_ROOT/build/ --config Release
        rm -fr $HDF5_ROOT/build
    fi

    # Add HDF5 to the environment variables
    HDF5_LIB=$(find "$HDF5_ROOT" -type d -name 'lib*' \
        -exec test -f '{}'/libhdf5_fortran.so \; -print 2>/dev/null) || true
    if [[ ! -d "$HDF5_LIB" ]]; then
        error "HDF5 not found at:"
        error "\t$HDF5_ROOT"
        error "Please set HDF5_ROOT to the directory containing"
        error "the HDF5 installation."
        error "You can download the source code from:"
        error "\thttps://github.com/HDFGroup/hdf5.git"
        exit 1
    fi

    export HDF5_ROOT=$(realpath $HDF5_LIB/../)
    export HDF5_DIR=$HDF5_ROOT
    export LD_LIBRARY_PATH="$HDF5_LIB:$LD_LIBRARY_PATH"
    export PKG_CONFIG_PATH="$HDF5_LIB/pkgconfig:$PKG_CONFIG_PATH"
}

# ============================================================================ #
# Ensure ADIOS2 is installed, if not install it.
#
# ADIOS2 is optional: nothing happens unless ADIOS2_DIR is set. A missing
# installation is built from source with MPI, SST and the Python bindings for
# the active Python (PYTHON_BIN, else python3 or python). Build options:
#   ADIOS2_VERSION        release tag without the "v" (dependency-versions.env)
#   ADIOS2_ENABLE_SST     ON (default) or OFF
#   ADIOS2_ENABLE_PYTHON  ON (default) or OFF
#   ADIOS2_ENABLE_HDF5    OFF (default) or ON; ON needs HDF5_ROOT. The POD
#                         stream uses SST only, and the HDF5 this script
#                         builds (2.x) is newer than ADIOS2 2.10 was written
#                         for.
#   ADIOS2_CXXFLAGS       extra C++ flags for the ADIOS2 build, e.g.
#                         "-include cstdint" for its bundled yaml-cpp with
#                         GCC 15.
function find_adios2() {
    check_environment
    local pyexe
    local pyver
    local cmake_args=()

    if [ -z "${ADIOS2_DIR:-}" ]; then
        return
    fi

    if ! find_python_executable >/dev/null; then
        error "Could not find python3 or python in PATH."
        exit 1
    fi
    pyexe="${PYTHON_EXECUTABLE}"
    pyver=$("${pyexe}" -c 'import sys; print(f"{sys.version_info.major}.{sys.version_info.minor}")')

    if [[ "${ADIOS2_DIR:0:1}" != "/" ]]; then
        ADIOS2_DIR="$EXTERNAL_DIR/$ADIOS2_DIR"
    fi

    ADIOS2_CONFIG="$ADIOS2_DIR/bin/adios2-config"

    if [[ ! -x "${ADIOS2_CONFIG}" ]]; then

        # Never try to build into a read-only prefix, such as one provided by
        # a module system.
        if [[ -d "$ADIOS2_DIR" && ! -w "$ADIOS2_DIR" ]]; then
            error "ADIOS2 not found under the read-only prefix:"
            error "\t$ADIOS2_DIR"
            error "It looks module-provided. Load a module that supplies"
            error "bin/adios2-config, or set ADIOS2_DIR to a writable path to"
            error "have one built there."
            exit 1
        fi

        if [[ "${ADIOS2_ENABLE_HDF5:-OFF}" == "ON" ]]; then
            find_hdf5
            if [ -z "${HDF5_ROOT:-}" ]; then
                error "ADIOS2_ENABLE_HDF5=ON needs HDF5_ROOT to be set."
                exit 1
            fi
        fi

        # Clone ADIOS2 from the repository if it does not exist.
        if [[ ! -d "$ADIOS2_DIR" || $(ls -A "$ADIOS2_DIR" | wc -l) -eq 0 ]]; then
            git clone --depth 1 --branch "v${ADIOS2_VERSION}" \
                https://github.com/ornladios/ADIOS2.git "$ADIOS2_DIR"
        fi

        # The Python directory is typed PATH so that it stays relative to the
        # install prefix: an untyped relative value is made absolute against
        # the current directory, which installs the Python package outside
        # ADIOS2_DIR.
        cmake_args=(
            -DCMAKE_BUILD_TYPE=RelWithDebInfo
            -DCMAKE_INSTALL_PREFIX="$ADIOS2_DIR"
            -DCMAKE_INSTALL_PYTHONDIR:PATH="lib/python${pyver}/site-packages"
            -DADIOS2_BUILD_EXAMPLES=OFF
            -DADIOS2_USE_MPI=ON
            -DADIOS2_USE_SST="${ADIOS2_ENABLE_SST:-ON}"
            -DADIOS2_USE_Python="${ADIOS2_ENABLE_PYTHON:-ON}"
            -DADIOS2_USE_Fortran=OFF
            -DADIOS2_USE_BZip2=OFF
            -DADIOS2_USE_HDF5="${ADIOS2_ENABLE_HDF5:-OFF}"
            -DBUILD_TESTING=OFF
            -DPython3_EXECUTABLE="$pyexe"
            -DPython_EXECUTABLE="$pyexe"
            -DPYTHON_EXECUTABLE="$pyexe"
            -DPython3_FIND_STRATEGY=LOCATION
            -DPython_FIND_STRATEGY=LOCATION
            -DCMAKE_C_COMPILER="${MPICC:-${CC:-cc}}"
            -DCMAKE_CXX_COMPILER="${MPICXX:-${CXX:-CC}}"
        )
        if [[ "${ADIOS2_ENABLE_HDF5:-OFF}" == "ON" ]]; then
            cmake_args+=(-DHDF5_ROOT="$HDF5_ROOT")
        fi
        if [ -n "${ADIOS2_CXXFLAGS:-}" ]; then
            cmake_args+=(-DCMAKE_CXX_FLAGS="$ADIOS2_CXXFLAGS")
        fi

        cmake -S "$ADIOS2_DIR" -B "$ADIOS2_DIR/build" "${cmake_args[@]}"
        cmake --build "$ADIOS2_DIR/build" --parallel $BUILD_JOBS
        cmake --install "$ADIOS2_DIR/build"
        rm -fr "$ADIOS2_DIR/build"
    fi

    if [ ! -x "${ADIOS2_CONFIG}" ]; then
        error "ADIOS2 not found at:"
        error "\t$ADIOS2_DIR"
        error "Please set ADIOS2_DIR to the directory containing"
        error "the ADIOS2 installation."
        exit 1
    fi

    export ADIOS2_DIR="$(realpath "$ADIOS2_DIR")"
    export PATH="$ADIOS2_DIR/bin:$PATH"

    [ -d "$ADIOS2_DIR/lib/pkgconfig" ] && \
        export PKG_CONFIG_PATH="$ADIOS2_DIR/lib/pkgconfig${PKG_CONFIG_PATH:+:$PKG_CONFIG_PATH}"
    [ -d "$ADIOS2_DIR/lib64/pkgconfig" ] && \
        export PKG_CONFIG_PATH="$ADIOS2_DIR/lib64/pkgconfig${PKG_CONFIG_PATH:+:$PKG_CONFIG_PATH}"

    [ -d "$ADIOS2_DIR/lib" ] && \
        export LD_LIBRARY_PATH="$ADIOS2_DIR/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
    [ -d "$ADIOS2_DIR/lib64" ] && \
        export LD_LIBRARY_PATH="$ADIOS2_DIR/lib64${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"

    # The Python bindings live under the prefix (see CMAKE_INSTALL_PYTHONDIR
    # above); a module-provided ADIOS2 may use lib64 instead.
    [ -d "$ADIOS2_DIR/lib/python${pyver}/site-packages" ] && \
        export PYTHONPATH="$ADIOS2_DIR/lib/python${pyver}/site-packages${PYTHONPATH:+:$PYTHONPATH}"
    [ -d "$ADIOS2_DIR/lib64/python${pyver}/site-packages" ] && \
        export PYTHONPATH="$ADIOS2_DIR/lib64/python${pyver}/site-packages${PYTHONPATH:+:$PYTHONPATH}"

    echo "Using ADIOS2_DIR=$ADIOS2_DIR"
    echo "Using Python=$pyexe"
}

# Return ADIOS2's C++ link flags in a form that libtool keeps in LIBS.  The
# installed adios2-config emits absolute library filenames, which libtool moves
# ahead of libneko.a and which are then discarded by linkers using --as-needed.
# Converting those filenames to -L/-l pairs preserves their position after
# libneko.a in the final link command.
function get_neko_adios2_link_flags() {
    local adios2_config_flags
    local adios2_flag
    local adios2_lib_dir
    local adios2_lib_name
    local adios2_libs=()

    if ! adios2_config_flags=$("$ADIOS2_CONFIG" --cxx-libs); then
        error "Failed to query ADIOS2 C++ link flags from:"
        error "\t$ADIOS2_CONFIG"
        return 1
    fi

    for adios2_flag in $adios2_config_flags; do
        case "$adios2_flag" in
        */lib*.so*|*/lib*.a)
            adios2_lib_dir=${adios2_flag%/*}
            adios2_lib_name=${adios2_flag##*/}
            adios2_lib_name=${adios2_lib_name#lib}
            adios2_lib_name=${adios2_lib_name%%.so*}
            adios2_lib_name=${adios2_lib_name%%.a}
            adios2_libs+=("-L$adios2_lib_dir" "-l$adios2_lib_name")
            ;;
        *)
            adios2_libs+=("$adios2_flag")
            ;;
        esac
    done

    if [[ " ${adios2_libs[*]} " != *" -lstdc++ "* ]]; then
        adios2_libs+=("-lstdc++")
    fi

    printf '%s ' "${adios2_libs[@]}"
}

# ============================================================================ #
# Ensure ParMETIS is installed, if not install it.

function find_parmetis() {
    check_environment

    # Determine the Parmetis installation directory
    PARMETIS_DIR=${PARMETIS_DIR:-"parmetis"}
    if [[ "${PARMETIS_DIR:0:1}" != "/" ]]; then
        PARMETIS_DIR="$EXTERNAL_DIR/$PARMETIS_DIR"
    fi

    if [[ -z "$(find $PARMETIS_DIR -name libparmetis.a)" ]]; then
        [ -z "$CURRENT_DIR" ] && CURRENT_DIR=$(pwd)
        CMAKE_GENERATOR_OLD=$CMAKE_GENERATOR
        CMAKE_GENERATOR="Unix Makefiles"

        # Download and install ParMETIS
        mkdir -p $PARMETIS_DIR && cd $PARMETIS_DIR
        wget https://github.com/mfem/tpls/raw/refs/heads/gh-pages/parmetis-4.0.3.tar.gz
        tar xzf parmetis-4.0.3.tar.gz
        cd parmetis-4.0.3

        # Modify the minimum requirement of cmake
        cmake_lists=$(find . -name CMakeLists.txt)
        for file in $cmake_lists; do
            sed -i 's/cmake_minimum_required(VERSION 2.8)/cmake_minimum_required(VERSION 3.11)/g' $file
        done

        # Compile the bundled metis library
        cd metis
        make config prefix=${PARMETIS_DIR}
        make -j $BUILD_JOBS && make install
        cd ../

        # Compile parmetis
        make config prefix=${PARMETIS_DIR}
        make -j $BUILD_JOBS && make install
        cd ../
        rm -rf parmetis-4.0.3 parmetis-4.0.3.tar.gz
        CMAKE_GENERATOR=$CMAKE_GENERATOR_OLD
        cd $CURRENT_DIR
    fi

    PARMETIS_LIB=$(find $PARMETIS_DIR -type d -name 'lib*' \
        -exec test -f '{}'/libparmetis.a \; -print)
    if [ -z "$PARMETIS_LIB" ]; then
        error "ParMETIS not found at:"
        error "\t$PARMETIS_DIR"
        error "Please set PARMETIS_DIR to the directory containing"
        error "the ParMETIS source code."
        error "You can download the source code from:"
        error "\thttps://github.com/KarypisLab/ParMETIS.git"
        exit 1
    fi

    export PARMETIS_DIR=$(realpath $PARMETIS_DIR)
}

# ============================================================================ #
# Ensure Neko is installed, if not install it.
function find_neko() {
    check_environment

    local neko_adios2_link_flags=""

    # Find the required dependencies for Neko
    find_json_fortran
    find_gslib
    find_hdf5
    find_adios2
    find_parmetis
    [ -n "$PFUNIT_DIR" ] && find_pfunit

    # ADIOS2 is available only after find_adios2 has run.  Keep its libraries
    # and any explicitly requested compatibility flags after libneko.a.
    if [ -n "$ADIOS2_DIR" ]; then
        neko_adios2_link_flags=$(get_neko_adios2_link_flags)
        neko_adios2_link_flags+="${NEKO_ADIOS2_EXTRA_LINK_FLAGS:-}"
    fi

    # Determine the Neko installation directory
    NEKO_DIR=${NEKO_DIR:-"neko"}
    if [ "${NEKO_DIR:0:1}" != "/" ]; then
        NEKO_DIR="$EXTERNAL_DIR/$NEKO_DIR"
    fi

    # Check if Neko is installed, if not install it.
    NEKO_LIB=$(find $NEKO_DIR -type d -name 'lib*' -maxdepth 1 \
        -exec test -f '{}'/libneko.a \; -print 2>/dev/null) || true

    if [[ $# -ge 1 ]]; then
        if [[ -d "$NEKO_LIB" && ! -f "$NEKO_DIR/configure.ac" ]]; then
            BUILD_NEKO="false"
        elif [ "$1" == "--build" ]; then
            BUILD_NEKO="true"
        fi
    fi

    # Build neko if requested.
    if [[ "$BUILD_NEKO" == true ]]; then

        # Clone Neko from the repository if it does not exist.
        if [[ ! -d "$NEKO_DIR" || $(ls -A $NEKO_DIR | wc -l) -eq 0 ]]; then
            git clone --depth 1 --branch $NEKO_VERSION \
                https://github.com/ExtremeFLOW/neko.git $NEKO_DIR
        fi

        # Apply Cray-specific patches before building on Cray systems
        if [[ -n "${CRAYPE_VERSION:-}" || "${PE_ENV:-}" == "CRAY" || -d "/opt/cray" ]]; then
            cray_patches=($(find $NEKO_DIR/patches/ -name 'cce_*.patch' -type f))
            for patch in "${cray_patches[@]}"; do
                if git -C "$NEKO_DIR" apply --check "$patch" 2>/dev/null; then
                    git -C "$NEKO_DIR" apply "$patch"
                fi
            done
        fi

        # Apply LUMI specific patches before building on LUMI systems
        lumi_patches=($(find $NEKO_DIR/patches/ -name 'lumi_*.patch' -type f))
        for patch in "${lumi_patches[@]}"; do
            if git -C "$NEKO_DIR" apply --check "$patch" 2>/dev/null; then
                git -C "$NEKO_DIR" apply "$patch"
            fi
        done

        # Determine available features
        FEATURES="--enable-contrib"
        [ "$NEKO_OPENMP" == true ] && FEATURES+=" --enable-openmp"
        [ -n "$GSLIB_DIR" ] && FEATURES+=" --with-gslib=$GSLIB_DIR"
        [ -n "$BLAS_DIR" ] && FEATURES+=" --with-blas=$BLAS_DIR"
        [ -n "$HDF5_DIR" ] && FEATURES+=" --with-hdf5=$HDF5_DIR"
        [ -n "$ADIOS2_DIR" ] && FEATURES+=" --with-adios2=$ADIOS2_DIR"
        [ -n "$PARMETIS_DIR" ] && FEATURES+=" --with-parmetis=$PARMETIS_DIR"
        [ -n "$PFUNIT_DIR" ] && FEATURES+=" --with-pfunit=$PFUNIT_DIR"

        # Handle device specific features
        if [ "$DEVICE_TYPE" == "CUDA" ]; then
            if [ -n "$CUDA_DIR" ]; then
                FEATURES+=" --with-cuda=$CUDA_DIR"
            else
                error "CUDA_DIR is not set."
                error "Please set CUDA_DIR to the directory containing"
                error "the CUDA installation."
                exit 1
            fi

            if [ -n "$NEKO_CUDA_ARCH" ]; then
                FEATURES+=" CUDA_ARCH=$NEKO_CUDA_ARCH"
            elif [ -n "$CUDA_ARCH" ]; then
                FEATURES+=" CUDA_ARCH=-arch=sm_$CUDA_ARCH"
            else
                error "CUDA architecture not set."
                exit 1
            fi

        elif [ "$DEVICE_TYPE" == "HIP" ]; then
            if [ -d "$HIP_DIR" ]; then
                FEATURES+=" --with-hip=$HIP_DIR"
            else
                error "HIP_DIR is not set."
                error "Please set HIP_DIR to the directory containing"
                error "the HIP installation."
                exit 1
            fi
        elif [ "$DEVICE_TYPE" != "CPU" ]; then
            printf "Device type not recognized: $DEVICE_TYPE\n"
            printf "\tValid options are: CPU, CUDA or HIP\n"
            printf "\tPlease submit an issue if you would like to see"
            printf " additional options.\n"
            exit 1
        fi

        # Add additional features to be applied by the user
        FEATURES+=" ${NEKO_CONFIG_FLAGS[@]}"

        [ -z "$CURRENT_DIR" ] && CURRENT_DIR=$(pwd)
        cd $NEKO_DIR
        NEKO_REBUILD=false
        if [[ ! -f "configure" || "$NEKO_CLEAN" == true ]]; then
            ./regen.sh
            NEKO_REBUILD=true
        fi
        if [[ ! -f Makefile || "$NEKO_REBUILD" == true ]]; then

            # Only apply the user-defined flags if they are set, otherwise use
            # the default internally.
            [ "${NEKO_FCFLAGS+set}" ] && export FCFLAGS="$NEKO_FCFLAGS"
            [ "${NEKO_CFLAGS+set}" ] && export CFLAGS="$NEKO_CFLAGS"
            [ "${NEKO_CXXFLAGS+set}" ] && export CXXFLAGS="$NEKO_CXXFLAGS"
            [ "${NEKO_HIPCC_FLAGS+set}" ] && export HIP_HIPCC_FLAGS="$NEKO_HIPCC_FLAGS"
            [ "${NEKO_CUDA_CFLAGS+set}" ] && export CUDA_CFLAGS="$NEKO_CUDA_CFLAGS"

            # ADIOS2 libraries must follow libneko.a, so pass them as LIBS.
            ./configure --prefix="$(realpath ./)" $FEATURES \
                ${neko_adios2_link_flags:+LIBS="$neko_adios2_link_flags"}
            NEKO_REBUILD=true
        fi

        # Update compile dependencies if makedepf90 is installed
        if [[ -n "$(which makedepf90 2>/dev/null)" && "$NEKO_REBUILD" == true ]]; then
            cp src/.depends src/.depends.bak
            cd $NEKO_DIR/src/ && make depend && cd $NEKO_DIR
            if ! diff src/.depends src/.depends.bak > /dev/null; then
                NEKO_REBUILD=true
            fi
            rm -f src/.depends.bak
        fi

        if [ "$NEKO_REBUILD" == true ]; then
            echo "Building and installing Neko, see logs for output"
            rm -f build.log check.log install.log
            [ "$NEKO_CLEAN" == true ] && make clean >> build.log
            make -j $BUILD_JOBS >> build.log
            [ "$NEKO_TEST" == true ] && make check -j $BUILD_JOBS >> check.log
            make install >> install.log
        fi

        # Revert the patches to keep the repository clean
        if [[ -n "${CRAYPE_VERSION:-}" || "${PE_ENV:-}" == "CRAY" || -d "/opt/cray" ]]; then
            for patch in "${cray_patches[@]}"; do
                if git -C "$NEKO_DIR" apply --reverse --check "$patch" 2>/dev/null; then
                    git -C "$NEKO_DIR" apply --reverse "$patch"
                fi
            done
        fi

         # Revert the patches to keep the repository clean
        for patch in "${lumi_patches[@]}"; do
            if git -C "$NEKO_DIR" apply --reverse --check "$patch" 2>/dev/null; then
                git -C "$NEKO_DIR" apply --reverse "$patch"
            fi
        done

        cd $CURRENT_DIR
    fi

    NEKO_LIB=$(find $NEKO_DIR -type d -name 'lib*' -maxdepth 1 \
        -exec test -f '{}'/libneko.a \; -print 2>/dev/null) || true
    if [ ! -d "$NEKO_LIB" ]; then
        error "Neko not found at:"
        error "\t$NEKO_DIR"
        error "Please set NEKO_DIR to the directory containing"
        error "the Neko source code."
        error "You can download the source code from:"
        error "\thttps://github.com/ExtremeFLOW/neko.git"
        exit 1
    fi

    # Check the device type supported by neko
    if [[ -n "$DEVICE_TYPE" && -f "$NEKO_LIB/pkgconfig/neko.pc" ]]; then
        PATTERN="(?<=backend=).*"
        NEKO_DEVICE=$(grep -oP "$PATTERN" $NEKO_LIB/pkgconfig/neko.pc) || true

        if [[ -n "$NEKO_DEVICE" && "$DEVICE_TYPE" != "$NEKO_DEVICE" ]]; then
            error "Neko device type does not match the requested device type."
            error "Please ensure that the Neko installation is correct."
            error "Requested device type: $DEVICE_TYPE"
            error "Neko device type: $NEKO_DEVICE"
            exit 1
        fi
    fi

    # Check that Neko supports OpenMP if it was requested. Neko records the
    # OpenMP flag of its compiler in the Cflags of neko.pc, which is also where
    # Neko-TOP picks it up. An already configured Neko is not reconfigured, so
    # the request would otherwise be silently ignored.
    if [[ "$NEKO_OPENMP" == true && -f "$NEKO_LIB/pkgconfig/neko.pc" ]]; then
        PATTERN='^Cflags:.*\s-(fopenmp|qopenmp|openmp|homp|mp|Kopenmp|xopenmp|omp|qsmp=omp)(\s|$)'
        if ! grep -qP "$PATTERN" $NEKO_LIB/pkgconfig/neko.pc; then
            error "OpenMP was requested, but Neko is built without it:"
            error "\t$(realpath $NEKO_LIB/../)"
            error "Please rerun with --clean-neko to reconfigure and rebuild"
            error "Neko with OpenMP."
            exit 1
        fi
    fi

    export NEKO_DIR=$(realpath $NEKO_LIB/../)
    export PKG_CONFIG_PATH=$NEKO_LIB/pkgconfig:$PKG_CONFIG_PATH
    export LD_LIBRARY_PATH=$NEKO_LIB:$LD_LIBRARY_PATH
    export PATH=$NEKO_DIR/bin:$PATH
}

# ============================================================================ #
# Enssure Cubit is installed, if not install it.
function find_cubit() {

    # Check if Cubit are available
    if command -v cubit 2>&1 1>/dev/null; then
        export cubit=$(command -v cubit)
    elif command -v coreform_cubit 2>&1 1>/dev/null; then
        export cubit=$(command -v coreform_cubit)
    elif command -v trelis 2>&1 1>/dev/null; then
        export cubit=$(command -v trelis)
    else
        error "Cubit not found."
        error "Please ensure it is installed and available in the PATH."
        exit 1
    fi
}

# ============================================================================ #
# Ensure ExodusII to Nek5000 is installed, if not install it.
function find_exo2nek() {
    find_nek5000

    # Check if exo2nek is available
    if command -v exo2nek 2>&1 1>/dev/null; then
        export exo2nek=$(command -v exo2nek)
    elif [ -x "$NEK5000_DIR/bin/exo2nek" ]; then
        export exo2nek="$NEK5000_DIR/bin/exo2nek"
    elif [ -x "$NEK5000_DIR/tools/maketools" ]; then

        [ -z "$CURRENT_DIR" ] && CURRENT_DIR=$(pwd)
        cd $NEK5000_DIR/tools

        ./maketools exo2nek
        cd $CURRENT_DIR
        export exo2nek="$NEK5000_DIR/bin/exo2nek"
    else
        error "exo2nek not found."
        error "Please ensure it is installed and available in the PATH."
        exit 1
    fi

}

# ============================================================================ #
# Ensure Rea2Nbin is installed.
function find_rea2nbin() {
    find_json_fortran
    find_hdf5

    # Check if rea2nbin is available
    if command -v rea2nbin 2>&1 1>/dev/null; then
        export rea2nbin=$(command -v rea2nbin)
    elif [ -x "$NEKO_DIR/bin/rea2nbin" ]; then
        export rea2nbin="$NEKO_DIR/bin/rea2nbin"
    else
        error "rea2nbin not found."
        error "Please ensure it is installed and available in the PATH."
        exit 1
    fi
}

# ============================================================================ #
# Ensure Gmsh is installed.
function find_gmsh() {
    # Check if gmsh is available
    if ! command -v gmsh 2>&1 1>/dev/null; then
        error "Gmsh not found."
        error "Please ensure it is installed and available in the PATH."
        exit 1
    fi
}

# ============================================================================ #
# Ensure Gmsh2Nek is installed.
function find_gmsh2nek() {

    # Check if gmsh2nek is available
    if command -v gmsh2nek 2>&1 1>/dev/null; then
        export gmsh2nek=$(command -v gmsh2nek)
    elif [ -x "$NEKO_DIR/bin/gmsh2nek" ]; then
        export gmsh2nek="$NEKO_DIR/bin/gmsh2nek"
    elif [ -f "$NEKO_DIR/contrib/gmsh2nek/compile.sh" ]; then
        tmp_dir=$(pwd)
        cd $NEKO_DIR/contrib/gmsh2nek
        ./compile.sh
        cd $tmp_dir
        export gmsh2nek="$NEKO_DIR/contrib/gmsh2nek/gmsh2nek"
    else
        error "gmsh2nek not found."
        error "Please ensure it is installed and available in the PATH."
        exit 1
    fi
}

# ============================================================================ #
# Helper function

function error() {
    echo -e "$1" >&2
}

function check_environment() {
    # Check the main directory and source the dependency versions file
    export MAIN_DIR=${MAIN_DIR:-$(realpath $(dirname $0)/../)}
    export EXTERNAL_DIR=${EXTERNAL_DIR:-$HOME/tmp/external}

    source $MAIN_DIR/config/dependency-versions.env
    mkdir -p $EXTERNAL_DIR
}
