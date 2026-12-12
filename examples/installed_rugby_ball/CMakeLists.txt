# The rugby ball example, built as a project of its own against an installed
# Neko-TOP. See readme.md.
#
#   cmake -S . -B build -DCMAKE_PREFIX_PATH=<Neko-TOP install prefix>
#   cmake --build build
cmake_minimum_required(VERSION 3.21)
project(installed_rugby_ball LANGUAGES Fortran)

find_package(Neko-TOP REQUIRED)

# The executable neko, with the topopt-user driver of Neko-TOP as its main
# program, and the user volume constraint in the module user.
neko_top_add_executable(neko DRIVER topopt-user SOURCES user.f90)
