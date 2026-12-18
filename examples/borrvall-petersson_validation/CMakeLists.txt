# The Borrvall-Petersson validation, built as a project of its own against an
# installed Neko-TOP. See readme.md.
#
#   cmake -S . -B build -DCMAKE_PREFIX_PATH=<Neko-TOP install prefix>
#   cmake --build build
#
# In the Neko-TOP source tree, examples/CMakeLists.txt builds the same
# executable from the same sources instead, so that run.sh finds it.
cmake_minimum_required(VERSION 3.21)
project(borrvall_petersson_validation LANGUAGES Fortran)

find_package(Neko-TOP REQUIRED)

# The executable neko, with the topopt-user driver of Neko-TOP as its main
# program, and the user volume constraint in the module user.
neko_top_add_executable(neko DRIVER topopt-user SOURCES user.f90)
