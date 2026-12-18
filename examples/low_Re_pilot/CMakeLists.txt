# Compile the POD pilot with its user-defined setup, which is that of low_Re.
set(DRIVER_TYPE "topopt-user")
set(EXTRA_SOURCES
    ${CMAKE_CURRENT_SOURCE_DIR}/user.f90
)

build_example(${DRIVER_TYPE})
