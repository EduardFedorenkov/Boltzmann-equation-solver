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

# Armadillo configuration
set(ARMADILLO_INCLUDE_DIR "C:/libs/armadillo-15.2.6/include")

# Common source / header lists (to be refactored into libraries later)
# set(BOLTZMANN_CORE_SOURCES
#     data_saver.cpp
#     distribution_func.cpp
#     elastic_collisions.cpp
#     space_grid.cpp
#     velocity_grid.cpp
# )
#
# set(BOLTZMANN_CORE_HEADERS
#     data_saver.h
#     distribution_func.h
#     elastic_collisions.h
#     particles.h
#     processes.h
#     profile.h
#     space_grid.h
#     test_runner.h
#     velocity_grid.h
# )
#
# In the next steps we may extract a proper library:
# add_library(boltzmann_core ${BOLTZMANN_CORE_SOURCES} ${BOLTZMANN_CORE_HEADERS})
# target_include_directories(boltzmann_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})

# Executable: simple transport solver
# add_executable(Boltzmann_simple_transport
#     Boltzmann_simple_transport.cpp
#     ${BOLTZMANN_CORE_SOURCES}
#     ${BOLTZMANN_CORE_HEADERS}
# )
#
# target_include_directories(Boltzmann_simple_transport
#     PRIVATE
#     ${CMAKE_CURRENT_SOURCE_DIR}
# )
#
# Executable: one-grid solver with correct collision step
# add_executable(Boltzmann_one_grid_correct_coll_step
#     Boltzmann_one_grid_correct_coll_step.cpp
#     ${BOLTZMANN_CORE_SOURCES}
#     ${BOLTZMANN_CORE_HEADERS}
# )
#
# target_include_directories(Boltzmann_one_grid_correct_coll_step
#     PRIVATE
#     ${CMAKE_CURRENT_SOURCE_DIR}
# )

# MKL test executable (now also works without MKL)
add_executable(mkl_test mkl_test.cpp)

# Configure Armadillo based on whether MKL is available and enabled
if(USE_MKL AND MKL_FOUND)
    message(STATUS "Building with MKL support")
    target_compile_definitions(mkl_test PRIVATE ARMA_USE_MKL)
    target_include_directories(mkl_test PRIVATE ${ARMADILLO_INCLUDE_DIR})
    # Try to use MKL::MKL target (modern oneMKL) or fall back to manual linking
    if(TARGET MKL::MKL)
        message(STATUS "Using MKL::MKL target")
        target_link_libraries(mkl_test PRIVATE MKL::MKL)
    elseif(DEFINED MKL_LIBRARIES AND MKL_LIBRARIES)
        message(STATUS "Using MKL_LIBRARIES variable")
        target_include_directories(mkl_test PRIVATE ${MKL_INCLUDE_DIRS})
        target_link_libraries(mkl_test PRIVATE ${MKL_LIBRARIES})
    else()
        # Manual linking for oneMKL - need to construct library list
        message(STATUS "Constructing MKL library list manually")
        if(DEFINED mkl_core_file AND DEFINED mkl_intel_ilp64_file AND DEFINED mkl_intel_thread_file)
            target_link_libraries(mkl_test PRIVATE 
                ${mkl_intel_ilp64_file}
                ${mkl_intel_thread_file}
                ${mkl_core_file}
            )
            # Also need OpenMP for Intel threading
            if(DEFINED OMP_DLL_DIR)
                message(STATUS "OpenMP DLL directory: ${OMP_DLL_DIR}")
            endif()
        else()
            message(WARNING "MKL found but cannot determine library files. Falling back to built-in BLAS/LAPACK.")
            target_compile_definitions(mkl_test PRIVATE
                ARMA_DONT_USE_BLAS
                ARMA_DONT_USE_LAPACK
            )
        endif()
    endif()
else()
    if(USE_MKL)
        message(STATUS "USE_MKL is ON but MKL not found - Building with Armadillo only (using built-in BLAS/LAPACK)")
    else()
        message(STATUS "USE_MKL is OFF - Building with Armadillo only (using built-in BLAS/LAPACK)")
    endif()
    target_compile_definitions(mkl_test PRIVATE
        ARMA_DONT_USE_BLAS    # Use Armadillo's built-in BLAS implementations
        ARMA_DONT_USE_LAPACK  # Use Armadillo's built-in LAPACK implementations
    )
    target_include_directories(mkl_test PRIVATE 
        ${ARMADILLO_INCLUDE_DIR}
    )
    # Armadillo will use its built-in implementations
    # No additional link libraries needed
endif()

# For Windows/MSVC, MKL doesn't export standard BLAS/LAPACK names directly
# We need to link with MKL's interface that provides standard names
# Check if we need additional MKL interface libraries
# The standard names (DGEMM_, etc.) are provided through MKL's LP64 interface
# For ILP64, we need to ensure compatibility
# Optionally enable testing infrastructure later using CTest / GoogleTest, etc.
# enable_testing()

