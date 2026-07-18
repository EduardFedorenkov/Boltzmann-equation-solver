add_executable(mkl_test mkl_test.cpp)

target_compile_features(mkl_test PRIVATE cxx_std_20)
target_link_libraries(mkl_test PRIVATE boltzmann_numerics)

add_test(NAME numerics_backend COMMAND mkl_test)

if(BOLTZMANN_USE_MKL AND MKL_ENV)
    set_tests_properties(numerics_backend PROPERTIES ENVIRONMENT "${MKL_ENV}")
endif()
