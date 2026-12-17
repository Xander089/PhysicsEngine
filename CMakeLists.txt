cmake_minimum_required(VERSION 3.24)

project(phys
    VERSION 0.1.0
    DESCRIPTION "Small 3D rigid body physics engine"
    LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Debug CACHE STRING "Build type" FORCE)
endif()

option(PHYS_BUILD_TESTS "Build unit tests" ON)
option(PHYS_BUILD_DEMO "Build the raylib demo app" ON)
option(PHYS_WARNINGS_AS_ERRORS "Treat compiler warnings as errors" OFF)
option(PHYS_SANITIZERS "Enable ASan + UBSan (GCC/Clang only)" OFF)

include(cmake/CompilerOptions.cmake)

add_subdirectory(physics)

if(PHYS_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()

if(PHYS_BUILD_DEMO)
    add_subdirectory(demo)
endif()
