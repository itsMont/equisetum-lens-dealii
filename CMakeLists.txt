##
#  Equisetum LENS project: synthetic hygromorph spore elaters in deal.II
#
#  Build:
#      mkdir build && cd build
#      cmake -DDEAL_II_DIR=/path/to/deal.II ..      (often not needed)
#      make -j2
#
#  The executables are placed in build/step-01-linear-diffusion/ and are run from the
#  repository root, e.g.
#      ./build/step-01-linear-diffusion/step-01 step-01-linear-diffusion/params/run-1d.prm
##
cmake_minimum_required(VERSION 3.13.4)

find_package(deal.II 9.4.0 REQUIRED
  HINTS ${deal.II_DIR} ${DEAL_II_DIR} ../ ../../ $ENV{DEAL_II_DIR}
  )
deal_ii_initialize_cached_variables()

project(equisetum_lens CXX)

# Default to an optimised build: the time loops are long and Debug mode
# (with all of deal.II's internal checks) is ~10x slower. Use
#   cmake -DCMAKE_BUILD_TYPE=Debug ..
# while developing new code, because the assertions catch many mistakes.
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Build type" FORCE)
endif()

set(EQUISETUM_COMMON_DIR ${CMAKE_CURRENT_SOURCE_DIR}/common)

add_subdirectory(step-01-linear-diffusion)
