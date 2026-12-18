# neko_top_add_executable(<name> DRIVER <driver> [SOURCES <source>...])
#
# Create an executable <name> whose main program is the Neko-TOP driver
# <driver>, one of `neko`, `neko-user`, `topopt` and `topopt-user`, compiled
# together with <source>s. The `neko-user` and `topopt-user` drivers use a
# module `user` with a subroutine `user_setup`, which one of the sources must
# provide.
#
# The executable links Neko-TOP::driver_<driver>, with the hyphen replaced by
# an underscore, which carries the driver source and links Neko-TOP. Its
# Fortran modules are written to a directory of its own, so that several
# executables in one project can each have their own `user` module.
#
# Installed with Neko-TOP and included by find_package(Neko-TOP).

function(neko_top_add_executable name)
    cmake_parse_arguments(PARSE_ARGV 1 arg "" "DRIVER" "SOURCES")

    if (arg_UNPARSED_ARGUMENTS)
        message(FATAL_ERROR "neko_top_add_executable: unknown arguments "
            "${arg_UNPARSED_ARGUMENTS}")
    endif()
    if (NOT arg_DRIVER)
        message(FATAL_ERROR "neko_top_add_executable: DRIVER is required")
    endif()

    string(REPLACE "-" "_" driver_name "driver_${arg_DRIVER}")
    set(driver_target Neko-TOP::${driver_name})
    if (NOT TARGET ${driver_target})
        message(FATAL_ERROR "neko_top_add_executable: unknown DRIVER "
            "'${arg_DRIVER}', expected one of neko, neko-user, topopt and "
            "topopt-user")
    endif()
    if (arg_DRIVER MATCHES "-user$" AND NOT arg_SOURCES)
        message(FATAL_ERROR "neko_top_add_executable: the ${arg_DRIVER} "
            "driver needs SOURCES providing the module `user`")
    endif()

    add_executable(${name} ${arg_SOURCES})
    target_link_libraries(${name} PRIVATE ${driver_target})
    set_target_properties(${name} PROPERTIES
        Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${name}_modules
    )
endfunction()
