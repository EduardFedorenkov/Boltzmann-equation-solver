# Тест MKL / Armadillo
add_executable(mkl_test mkl_test.cpp)

target_include_directories(mkl_test PRIVATE ${ARMADILLO_INCLUDE_DIRS})
target_link_libraries(mkl_test PRIVATE ${ARMADILLO_LIBRARIES})

# MKL поддержка (опционально)
if(USE_MKL AND MKL_FOUND)
    message(STATUS "Building mkl_test with MKL support")
    target_compile_definitions(mkl_test PRIVATE ARMA_USE_MKL)

    if(TARGET MKL::MKL)
        target_link_libraries(mkl_test PRIVATE MKL::MKL)
    elseif(DEFINED MKL_LIBRARIES AND MKL_LIBRARIES)
        target_include_directories(mkl_test PRIVATE ${MKL_INCLUDE_DIRS})
        target_link_libraries(mkl_test PRIVATE ${MKL_LIBRARIES})
    endif()
else()
    message(STATUS "Building mkl_test without MKL (using built-in BLAS/LAPACK)")
    target_compile_definitions(mkl_test PRIVATE
        ARMA_DONT_USE_BLAS
        ARMA_DONT_USE_LAPACK
    )
endif()