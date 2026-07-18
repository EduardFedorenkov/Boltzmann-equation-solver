add_library(boltzmann_core STATIC
    data_saver.cpp
    distribution_func.cpp
    elastic_collisions.cpp
    space_grid.cpp
    velocity_grid.cpp
)

target_compile_features(boltzmann_core PUBLIC cxx_std_20)

target_include_directories(boltzmann_core PUBLIC
    $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)

# Armadillo is used by the public headers, so its usage requirements must be
# propagated to all consumers of boltzmann_core.
target_link_libraries(boltzmann_core PUBLIC boltzmann_numerics)
