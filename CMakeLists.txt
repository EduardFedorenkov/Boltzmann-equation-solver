cmake_minimum_required(VERSION 3.15)

# Project configuration
project(BoltzmannEquationSolver
    VERSION 0.1.0
    LANGUAGES CXX
)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Option to disable MKL (for testing Armadillo-only build)
option(USE_MKL "Use Intel MKL with Armadillo" ON)

# Find MKL (optional)
if(USE_MKL)
    # Set MKL interface to LP64 for Armadillo compatibility
    # Armadillo expects standard BLAS/LAPACK symbols (LP64 interface)
    set(MKL_INTERFACE_FULL "intel_lp64" CACHE STRING "MKL interface type")
    find_package(MKL CONFIG QUIET)
    if(NOT MKL_FOUND)
        # Try non-CONFIG mode as fallback
        find_package(MKL QUIET)
    endif()
endif()

# Armadillo configuration - use system-installed Armadillo on Linux
if(UNIX AND NOT APPLE)
    find_package(Armadillo REQUIRED)
else()
    set(ARMADILLO_INCLUDE_DIR "C:/libs/armadillo-15.2.6/include")
endif()

# Add subdirectories
add_subdirectory(src/core)
add_subdirectory(src/tests/mkl_test)
add_subdirectory(src/apps/simple_transport)
add_subdirectory(src/apps/one_grid_solver)
