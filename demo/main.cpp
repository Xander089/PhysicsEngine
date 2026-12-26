#include <raylib.h>

#include <string>

#include "phys/version.hpp"
#include "phys/dynamics/world.hpp"

using namespace phys;

int main() {
    InitWindow(1280, 720, "phys demo");
    SetTargetFPS(60);

    Camera3D camera{};
    camera.position = {8.0f, 6.0f, 8.0f};
    camera.target = {0.0f, 0.0f, 0.0f};
    camera.up = {0.0f, 1.0f, 0.0f};
    camera.fovy = 45.0f;
    camera.projection = CAMERA_PERSPECTIVE;

    const std::string title = "phys " + std::string(phys::versionString());

    while (!WindowShouldClose()) {

        Real frameTime = static_cast<Real>(GetFrameTime()); 
        if ( frameTime > 0.25 ) frameTime = 0.25;


        // render
        UpdateCamera(&camera, CAMERA_ORBITAL);

        BeginDrawing();
        ClearBackground(RAYWHITE);
        BeginMode3D(camera);
        DrawGrid(20, 1.0f);
        DrawCube({0.0f, 0.5f, 0.0f}, 1.0f, 1.0f, 1.0f, SKYBLUE);
        DrawCubeWires({0.0f, 0.5f, 0.0f}, 1.0f, 1.0f, 1.0f, DARKBLUE);
        EndMode3D();
        DrawText(title.c_str(), 10, 10, 20, DARKGRAY);
        DrawFPS(10, 40);
        EndDrawing();
    }

    CloseWindow();
    return 0;
}
