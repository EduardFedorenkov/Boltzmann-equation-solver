# Библиотека ядра Boltzmann
add_library(boltzmann_core STATIC
    data_saver.cpp
    distribution_func.cpp
    elastic_collisions.cpp
    space_grid.cpp
    velocity_grid.cpp
)

target_include_directories(boltzmann_core PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/../../include
)

# Линковка с Armadillo для библиотеки ядра
target_link_libraries(boltzmann_core PRIVATE ${ARMADILLO_LIBRARIES})