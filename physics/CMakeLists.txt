add_library(phys
    src/version.cpp
    src/rigid_body.cpp
    src/world.cpp
)
add_library(phys::phys ALIAS phys)

target_include_directories(phys PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
)
target_compile_features(phys PUBLIC cxx_std_20)
phys_set_project_options(phys)
