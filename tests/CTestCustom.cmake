# Read by ctest before it runs the tests of the build tree, to which this file
# is copied (see tests/CMakeLists.txt).
#
# Run the tests with one OpenMP thread per rank unless the caller asks for
# another count. Without a default, an OpenMP-enabled Neko starts one thread
# per hardware thread in every rank of every test `ctest -j` runs in parallel.
# A test setting OMP_NUM_THREADS in its ENVIRONMENT property keeps that value.
if (NOT DEFINED ENV{OMP_NUM_THREADS})
    set(ENV{OMP_NUM_THREADS} 1)
endif()
