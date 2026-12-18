# The POD cases use the same user-defined setup (inflow profile, scalar
# initial and boundary values) as their checkpoint twins.
set(DRIVER_TYPE "topopt-user")
set(EXTRA_SOURCES
    ${CMAKE_CURRENT_SOURCE_DIR}/../../checkpoint/user.f90
)

build_example(${DRIVER_TYPE})
