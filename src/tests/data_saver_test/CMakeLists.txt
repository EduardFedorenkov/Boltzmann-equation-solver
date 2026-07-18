add_executable(data_saver_test data_saver_test.cpp)

target_compile_features(data_saver_test PRIVATE cxx_std_20)
target_link_libraries(data_saver_test PRIVATE boltzmann_core)

add_test(NAME data_saver COMMAND data_saver_test)
