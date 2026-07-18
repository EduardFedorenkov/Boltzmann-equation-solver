cmake_minimum_required(VERSION 3.18)

project(BoltzmannEquationSolver
    VERSION 0.1.0
    LANGUAGES CXX
)

option(BOLTZMANN_USE_MKL
    "Use Intel oneMKL as the Armadillo BLAS/LAPACK backend"
    ON
)
option(BOLTZMANN_BUILD_APPS "Build solver applications" ON)
option(BOLTZMANN_ENABLE_PROFILING
    "Enable LOG_DURATION timing output"
    OFF
)

if(BOLTZMANN_ENABLE_PROFILING)
    add_compile_definitions(BOLTZMANN_ENABLE_PROFILING)
endif()

include(CTest)

# The project uses Armadillo directly, without its optional wrapper library.
# FindArmadillo derives mandatory BLAS/LAPACK dependencies from config.hpp,
# which prevents configuring the intentionally backend-free build. Find only
# the headers here and model the selected backend below.
find_path(ARMADILLO_INCLUDE_DIR
    NAMES armadillo
    DOC "Path to the Armadillo include directory"
)
if(NOT ARMADILLO_INCLUDE_DIR)
    message(FATAL_ERROR
        "Armadillo headers were not found. Set ARMADILLO_INCLUDE_DIR."
    )
endif()

add_library(Armadillo::Armadillo INTERFACE IMPORTED)
set_target_properties(Armadillo::Armadillo PROPERTIES
    INTERFACE_INCLUDE_DIRECTORIES "${ARMADILLO_INCLUDE_DIR}"
)

add_library(boltzmann_numerics INTERFACE)
target_link_libraries(boltzmann_numerics INTERFACE Armadillo::Armadillo)
target_compile_definitions(boltzmann_numerics INTERFACE ARMA_DONT_USE_WRAPPER)

if(BOLTZMANN_USE_MKL)
    # Armadillo uses the LP64 BLAS/LAPACK interface.
    set(MKL_INTERFACE_FULL "intel_lp64" CACHE STRING "oneMKL integer interface")
    set(MKL_LINK "dynamic" CACHE STRING "oneMKL linkage")
    set(MKL_THREADING "intel_thread" CACHE STRING "oneMKL threading backend")

    find_package(MKL CONFIG REQUIRED)

    target_link_libraries(boltzmann_numerics INTERFACE MKL::MKL)
    target_compile_definitions(boltzmann_numerics INTERFACE
        ARMA_USE_MKL
        BOLTZMANN_NUMERICAL_BACKEND="Intel oneMKL"
    )
else()
    # Armadillo calls the BLAS/LAPACK API directly because its wrapper library
    # is disabled above. A non-MKL build therefore still needs both backends.
    find_package(BLAS REQUIRED)
    find_package(LAPACK REQUIRED)

    target_link_libraries(boltzmann_numerics INTERFACE
        BLAS::BLAS
        LAPACK::LAPACK
    )
    target_compile_definitions(boltzmann_numerics INTERFACE
        BOLTZMANN_NUMERICAL_BACKEND="Armadillo with BLAS/LAPACK"
    )
endif()

add_subdirectory(src/core)

if(BOLTZMANN_BUILD_APPS)
    add_subdirectory(src/apps/simple_transport)
    add_subdirectory(src/apps/one_grid_solver)
endif()

if(BUILD_TESTING)
    add_subdirectory(src/tests)
endif()
