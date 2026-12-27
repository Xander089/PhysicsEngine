include(FetchContent)

set(BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
set(BUILD_GAMES OFF CACHE BOOL "" FORCE)
FetchContent_Declare(raylib
    GIT_REPOSITORY https://github.com/raysan5/raylib.git
    GIT_TAG        5.5
    GIT_SHALLOW    TRUE
    SYSTEM  # third-party headers: do not apply our warnings to them
)
FetchContent_MakeAvailable(raylib)

add_executable(phys_demo
    main.cpp
)
target_link_libraries(phys_demo PRIVATE phys::phys raylib)
phys_set_project_options(phys_demo)
