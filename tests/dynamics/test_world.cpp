#include "../math/test_helpers.hpp"

#include "phys/dynamics/inertia.hpp"
#include "phys/dynamics/world.hpp"

#include <cmath>

using namespace phys;
using namespace phys::test;
using Catch::Matchers::WithinAbs;

namespace {

    RigidBody UnitBox() {
        RigidBody b;
        b.InitializeInertia(1, InertiaBox(1, {0.5, 0.5, 0.5}));
        return b;
    }

    // Moves and spins, so that every simulated step changes its state.
    RigidBody MovingBox() {
        RigidBody b = UnitBox();
        b.velocity = {1, 0, 0};
        b.angularVelocity = {0, 0, 1};
        return b;
    }

    void CheckSameState(const RigidBody& a, const RigidBody& b) {
        CheckNear(a.transform.pos, b.transform.pos);
        CheckNear(a.transform.rot, b.transform.rot);
        CheckNear(a.velocity, b.velocity);
        CheckNear(a.angularVelocity, b.angularVelocity);
    }

}

TEST_CASE("World Update drops time beyond the substep limit", "[dynamics][world]") {
    // Powers of two, so that step arithmetic is exact.
    World world{64, 1};
    const Real dt = Real(1) / 64;

    // 100.5 steps requested, far more than the limit.
    CHECK_THAT(world.Update(Real(100.5) * dt), WithinAbs(0.5, 1e-12));

    // No backlog: the next frame adds only its own time.
    const BodyId id = world.CreateBody(UnitBox());
    CHECK_THAT(world.Update(Real(0.25) * dt), WithinAbs(0.75, 1e-12));
    CHECK(world.Body(id).transform.pos.y == Real(0));
}

TEST_CASE("World InterpolatedTransform handles quaternions of opposite sign", "[dynamics][world]") {
    World world{64, 1};
    const Real dt = Real(1) / 64;
    const BodyId id = world.CreateBody(UnitBox());
    world.Update(dt);

    // Previous state is the identity; -q is the same rotation as q.
    const Quat q = Quat::FromAxisAngle({0, 0, 1}, 1);
    world.Body(id).transform.rot = q * Real(-1);

    const Quat mid = world.InterpolatedTransform(id, Real(0.5)).rot;
    CHECK_THAT(mid.Len(), WithinAbs(1.0, 1e-12));
    // |dot| = 1 means same rotation, regardless of sign.
    CHECK_THAT(std::abs(Dot(mid, Quat::FromAxisAngle({0, 0, 1}, Real(0.5)))), WithinAbs(1.0, 1e-12));
}

TEST_CASE("World Update runs the expected number of steps", "[dynamics][world]") {
    const Real dt = Real(1) / 64;
    World updated{64, 1};
    World stepped{64, 1};
    const BodyId a = updated.CreateBody(MovingBox());
    const BodyId b = stepped.CreateBody(MovingBox());

    SECTION("whole steps are simulated, the fraction becomes alpha") {
        CHECK_THAT(updated.Update(Real(3.5) * dt), WithinAbs(0.5, 1e-12));
        for (int i = 0; i < 3; ++i){
            stepped.IntegrationStepVel(dt);
            stepped.IntegrationStepPos(dt);
        } 
        CheckSameState(updated.Body(a), stepped.Body(b));
    }

    SECTION("at most 8 steps per call") {
        updated.Update(Real(100.5) * dt);
        for (int i = 0; i < 8; ++i) {
            stepped.IntegrationStepVel(dt);
            stepped.IntegrationStepPos(dt);
        }
        CheckSameState(updated.Body(a), stepped.Body(b));
    }
}

TEST_CASE("World simulation does not depend on the frame rate", "[dynamics][world]") {
    const Real dt = Real(1) / 64;
    World slow{64, 1};
    World fast{64, 1};
    const BodyId a = slow.CreateBody(MovingBox());
    const BodyId b = fast.CreateBody(MovingBox());

    // Same total time: 1 frame of 4 steps, 16 frames of a quarter step.
    slow.Update(4 * dt);
    for (int i = 0; i < 16; ++i) fast.Update(dt / 4);

    CHECK(slow.Body(a).transform.pos.y != Real(0));
    CheckSameState(slow.Body(a), fast.Body(b));
}

TEST_CASE("World Update accumulates frames shorter than a step", "[dynamics][world]") {
    const Real dt = Real(1) / 64;
    World world{64, 1};
    const BodyId id = world.CreateBody(MovingBox());
    const RigidBody initial = world.Body(id);

    CHECK_THAT(world.Update(Real(0.5) * dt), WithinAbs(0.5, 1e-12));
    CheckSameState(world.Body(id), initial);

    // The second half completes the step.
    CHECK_THAT(world.Update(Real(0.5) * dt), WithinAbs(0.0, 1e-12));
    CHECK(world.Body(id).transform.pos.x > initial.transform.pos.x);
}

TEST_CASE("World InterpolatedTransform interpolates the position", "[dynamics][world]") {
    const Real dt = Real(1) / 64;
    World world{64, 1};
    const BodyId id = world.CreateBody(MovingBox());

    // Two steps, so that the previous state is not just the initial one.
    world.IntegrationStepVel(dt);
    world.IntegrationStepPos(dt);
    const Vec3 previous = world.Body(id).transform.pos;
    world.IntegrationStepVel(dt);
    world.IntegrationStepPos(dt);
    const Vec3 current = world.Body(id).transform.pos;

    CheckNear(world.InterpolatedTransform(id, 0).pos, previous);
    CheckNear(world.InterpolatedTransform(id, 1).pos, current);
    CheckNear(world.InterpolatedTransform(id, Real(0.5)).pos, (previous + current) * Real(0.5));
}
