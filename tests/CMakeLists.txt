include(FetchContent)
FetchContent_Declare(Catch2
    GIT_REPOSITORY https://github.com/catchorg/Catch2.git
    GIT_TAG        v3.7.1
    GIT_SHALLOW    TRUE
)
FetchContent_MakeAvailable(Catch2)

add_executable(phys_tests
    test_version.cpp
    math/test_vec3.cpp
    math/test_mat3.cpp
    math/test_quat.cpp
    math/test_transform.cpp
    dynamics/test_rigid_body.cpp
    dynamics/test_inertia.cpp
    dynamics/test_integration.cpp
    dynamics/test_world.cpp
)
target_link_libraries(phys_tests PRIVATE phys::phys Catch2::Catch2WithMain)
phys_set_project_options(phys_tests)

list(APPEND CMAKE_MODULE_PATH ${catch2_SOURCE_DIR}/extras)
include(Catch)
catch_discover_tests(phys_tests)
