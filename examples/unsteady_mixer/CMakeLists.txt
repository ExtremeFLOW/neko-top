# The checkpoint cases share one executable; every POD case has a folder and
# an executable of its own, built from the same user-defined setup.
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/checkpoint)
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/POD/steady)
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/POD/transient)
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/POD/turbulent)
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/POD/turbulent_7500)
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/POD/turbulent_10000)
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/POD/pilot)
