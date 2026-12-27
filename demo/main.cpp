#include <raylib.h>
#include <raymath.h>

#include <string>

#include "phys/version.hpp"
#include "phys/dynamics/world.hpp"
#include "phys/dynamics/inertia.hpp"

using namespace phys;

static Vector3 ToRaylib(const Vec3& v)
{
    return {
        static_cast<float>(v.x), 
        static_cast<float>(v.y), 
        static_cast<float>(v.z)};
}

static Quaternion ToRaylib(const Quat& q)
{
    return {
        static_cast<float>(q.x), 
        static_cast<float>(q.y), 
        static_cast<float>(q.z), 
        static_cast<float>(q.w)};
}

static void DrawBoxFromPhysics(
    const Model& model,
    const World& world, 
    const Vec3& halfExtents,
    BodyId id, 
    Real alpha){
        
        phys::Transform boxTransform = world.InterpolatedTransform(id, alpha);
        Vector3 position = ToRaylib(boxTransform.pos);
        Quaternion rotation = ToRaylib(boxTransform.rot);
        Vector3 boxSize = ToRaylib(halfExtents * Real(2));
        Vector3 rotationAxis = {0.0f, 1.0f, 0.0f};
        float rotationAngleRad = 0.0f;
        QuaternionToAxisAngle(rotation, &rotationAxis, &rotationAngleRad);
        DrawModelEx(model,position,rotationAxis,rotationAngleRad * RAD2DEG,boxSize,SKYBLUE);
        DrawModelWiresEx(model,position,rotationAxis,rotationAngleRad * RAD2DEG,boxSize,DARKBLUE);

    }

int main()
{

    // World creation
    std::uint32_t phisicsStepsPerSecond = 60;
    std::uint32_t maxBodycount = 10;
    Vec3 gravity{0, -kGravity, 0};
    World world{phisicsStepsPerSecond, maxBodycount};
    world.SetGravity(gravity);

    // Rigid body box
    Vec3 boxHalfExtents{0.5, 0.5, 0.5};
    Real boxMass{1.0};
    RigidBody box;
    box.InitializeInertia(boxMass, InertiaBox(boxMass, boxHalfExtents));
    box.transform.pos = {0, 5, 0};
    BodyId id = world.CreateBody(box);

    InitWindow(1280, 720, "phys demo");
    int FPS = 60;
    SetTargetFPS(FPS);

    Camera3D camera{};
    camera.position = {8.0f, 6.0f, 8.0f};
    camera.target = {0.0f, 0.0f, 0.0f};
    camera.up = {0.0f, 1.0f, 0.0f};
    camera.fovy = 45.0f;
    camera.projection = CAMERA_PERSPECTIVE;

    const std::string title = "phys " + std::string(phys::versionString());

    // Initialization
    Mesh cubeMesh = GenMeshCube(1.0f, 1.0f, 1.0f);
    Model cubeModel = LoadModelFromMesh(cubeMesh);

    while (!WindowShouldClose())
    {

        Real frameTime = static_cast<Real>(GetFrameTime());
        Real alpha = world.Update(frameTime);
        
        // render
        // UpdateCamera(&camera, CAMERA_ORBITAL);
        
        BeginDrawing();
        ClearBackground(RAYWHITE);
        BeginMode3D(camera);
        DrawGrid(20, 1.0f);

        DrawBoxFromPhysics(cubeModel, world, boxHalfExtents, id, alpha);
        EndMode3D();
        DrawText(title.c_str(), 10, 10, 20, DARKGRAY);
        DrawFPS(10, 40);
        EndDrawing();
    }

    CloseWindow();
    return 0;
}
