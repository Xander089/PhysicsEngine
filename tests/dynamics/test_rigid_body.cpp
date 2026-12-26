#include "../math/test_helpers.hpp"

#include "phys/dynamics/rigid_body.hpp"

#include <cmath>

using namespace phys;
using namespace phys::test;
using Catch::Matchers::WithinAbs;

namespace {

    constexpr Real kPi = Real(3.141592653589793238462643383279502884);

    // Mass 2, principal moments 1, 2, 4: the inverse inertia is diag(1, 0.5, 0.25).
    constexpr Real kMass = 2;
    Mat3 SampleInertia() { return Mat3::Diagonal({1, 2, 4}); }
    Mat3 SampleInvInertia() { return Mat3::Diagonal({1, Real(0.5), Real(0.25)}); }

    // A dynamic body at (10, 0, 0) with identity rotation.
    RigidBody SampleBody() {
        RigidBody b;
        b.transform.pos = {10, 0, 0};
        b.InitializeInertia(kMass, SampleInertia());
        return b;
    }

    Quat GenericRot() { return Quat::FromAxisAngle({1, -2, 3}, Real(0.7)); }

}

TEST_CASE("RigidBody default state", "[dynamics][rigidbody]") {
    const RigidBody b;

    CHECK(b.IsStatic());
    CHECK(Equal(b.velocity, {0, 0, 0}));
    CHECK(Equal(b.angularVelocity, {0, 0, 0}));
    CHECK(Equal(b.force, {0, 0, 0}));
    CHECK(Equal(b.torque, {0, 0, 0}));
}

TEST_CASE("RigidBody InitializeInertia", "[dynamics][rigidbody]") {
    SECTION("stores the inverse mass and the inverse local inertia") {
        const RigidBody b = SampleBody();
        CHECK(b.invMass == Real(0.5));
        CHECK_FALSE(b.IsStatic());
        CheckNear(b.invInertiaTensorLocal, SampleInvInertia());
    }
    SECTION("with identity rotation the world inertia equals the local one") {
        const RigidBody b = SampleBody();
        CheckNear(b.invInertiaTensorWorld, b.invInertiaTensorLocal);
    }
    SECTION("uses the current rotation for the world inertia") {
        RigidBody b;
        b.transform.rot = Quat::FromAxisAngle({0, 0, 1}, kPi / 2);
        b.InitializeInertia(kMass, SampleInertia());
        // 90 degrees about Z swaps the X and Y moments.
        CheckNear(b.invInertiaTensorWorld, Mat3::Diagonal({Real(0.5), 1, Real(0.25)}));
    }
}

TEST_CASE("RigidBody SetStatic", "[dynamics][rigidbody]") {
    RigidBody b = SampleBody();
    b.SetStatic();

    CHECK(b.IsStatic());
    CHECK(b.invMass == 0);
    CHECK(Equal(b.invInertiaTensorLocal, Mat3::Zero()));
    CHECK(Equal(b.invInertiaTensorWorld, Mat3::Zero()));
}

TEST_CASE("RigidBody force and torque accumulators", "[dynamics][rigidbody]") {
    RigidBody b = SampleBody();

    SECTION("ApplyForce accumulates and produces no torque") {
        b.ApplyForce({1, 2, 3});
        b.ApplyForce({-1, 0, 1});
        CHECK(Equal(b.force, {0, 2, 4}));
        CHECK(Equal(b.torque, {0, 0, 0}));
    }
    SECTION("ApplyForceAtPoint at the center of mass produces no torque") {
        b.ApplyForceAtPoint({1, 2, 3}, b.transform.pos);
        CHECK(Equal(b.force, {1, 2, 3}));
        CHECK(Equal(b.torque, {0, 0, 0}));
    }
    SECTION("ApplyForceAtPoint off center: whole force plus torque r x F") {
        // Pushing the right side (+X) upwards (+Y) spins the body counter-clockwise about Z.
        b.ApplyForceAtPoint({0, 1, 0}, b.transform.pos + Vec3{1, 0, 0});
        CHECK(Equal(b.force, {0, 1, 0}));
        CHECK(Equal(b.torque, {0, 0, 1}));
    }
    SECTION("ApplyForceAtPoint: the lever arm is measured from pos, not from the origin") {
        // The point (11, 0, 0) is 1 unit from the center of mass but 11 from the world origin.
        b.ApplyForceAtPoint({0, 2, 0}, {11, 0, 0});
        CHECK(Equal(b.torque, {0, 0, 2}));
    }
    SECTION("ApplyForceAtPoint: a force along the lever arm produces no torque") {
        b.ApplyForceAtPoint({3, 0, 0}, b.transform.pos + Vec3{1, 0, 0});
        CHECK(Equal(b.torque, {0, 0, 0}));
    }
    SECTION("ApplyTorque accumulates") {
        b.ApplyTorque({1, 0, 0});
        b.ApplyTorque({0, 0, 2});
        CHECK(Equal(b.torque, {1, 0, 2}));
        CHECK(Equal(b.force, {0, 0, 0}));
    }
    SECTION("ClearAccumulators resets force and torque, not the velocities") {
        b.velocity = {1, 2, 3};
        b.angularVelocity = {4, 5, 6};
        b.ApplyForceAtPoint({0, 1, 0}, b.transform.pos + Vec3{1, 0, 0});
        b.ClearAccumulators();
        CHECK(Equal(b.force, {0, 0, 0}));
        CHECK(Equal(b.torque, {0, 0, 0}));
        CHECK(Equal(b.velocity, {1, 2, 3}));
        CHECK(Equal(b.angularVelocity, {4, 5, 6}));
    }
}

TEST_CASE("RigidBody ApplyImpulse", "[dynamics][rigidbody]") {
    SECTION("changes the velocity by j / m, immediately") {
        RigidBody b = SampleBody();
        b.velocity = {1, 0, 0};
        b.ApplyImpulse({2, 4, -6});
        CHECK(Equal(b.velocity, {2, 2, -3}));
        CHECK(Equal(b.angularVelocity, {0, 0, 0}));
        // Impulses do not go through the accumulators.
        CHECK(Equal(b.force, {0, 0, 0}));
    }
    SECTION("does not move a static body") {
        RigidBody b = SampleBody();
        b.SetStatic();
        b.ApplyImpulse({2, 4, -6});
        CHECK(Equal(b.velocity, {0, 0, 0}));
    }
}

TEST_CASE("RigidBody ApplyImpulseAtPoint", "[dynamics][rigidbody]") {
    SECTION("at the center of mass: no angular velocity") {
        RigidBody b = SampleBody();
        b.ApplyImpulseAtPoint({2, 4, -6}, b.transform.pos);
        CHECK(Equal(b.velocity, {1, 2, -3}));
        CHECK(Equal(b.angularVelocity, {0, 0, 0}));
    }
    SECTION("off center: linear part j / m, angular part invI (r x j)") {
        RigidBody b = SampleBody();
        b.ApplyImpulseAtPoint({0, 2, 0}, b.transform.pos + Vec3{1, 0, 0});
        CHECK(Equal(b.velocity, {0, 1, 0}));
        // r x j = (0, 0, 2), invI_zz = 0.25
        CHECK(Equal(b.angularVelocity, {0, 0, Real(0.5)}));
    }
    SECTION("uses the world inertia of a rotated body") {
        RigidBody b;
        b.transform.rot = Quat::FromAxisAngle({0, 0, 1}, kPi / 2);
        b.InitializeInertia(kMass, SampleInertia());
        // r x j = (2, 0, 0): about world X, which is the body's Y axis (invI = 0.5).
        b.ApplyImpulseAtPoint({0, 0, 2}, b.transform.pos + Vec3{0, 1, 0});
        CheckNear(b.angularVelocity, {1, 0, 0});
    }
    SECTION("does not move a static body") {
        RigidBody b = SampleBody();
        b.SetStatic();
        b.ApplyImpulseAtPoint({0, 2, 0}, b.transform.pos + Vec3{1, 0, 0});
        CHECK(Equal(b.velocity, {0, 0, 0}));
        CHECK(Equal(b.angularVelocity, {0, 0, 0}));
    }
}

TEST_CASE("RigidBody VelocityAtPoint", "[dynamics][rigidbody]") {
    RigidBody b = SampleBody();

    SECTION("pure translation: every point moves with the body") {
        b.velocity = {1, 2, 3};
        CHECK(Equal(b.VelocityAtPoint(b.transform.pos), {1, 2, 3}));
        CHECK(Equal(b.VelocityAtPoint({-5, 7, 0}), {1, 2, 3}));
    }
    SECTION("pure rotation about Z: omega x r, counter-clockwise") {
        b.angularVelocity = {0, 0, 1};
        CHECK(Equal(b.VelocityAtPoint(b.transform.pos + Vec3{1, 0, 0}), {0, 1, 0}));
        CHECK(Equal(b.VelocityAtPoint(b.transform.pos + Vec3{0, 1, 0}), {-1, 0, 0}));
    }
    SECTION("the center of mass moves with the linear velocity only") {
        b.velocity = {1, 2, 3};
        b.angularVelocity = {4, -5, 6};
        CHECK(Equal(b.VelocityAtPoint(b.transform.pos), {1, 2, 3}));
    }
    SECTION("translation and rotation add up") {
        b.velocity = {1, 0, 0};
        b.angularVelocity = {0, 0, 2};
        CHECK(Equal(b.VelocityAtPoint(b.transform.pos + Vec3{1, 0, 0}), {1, 2, 0}));
    }
}

TEST_CASE("RigidBody UpdateInertiaWorld", "[dynamics][rigidbody]") {
    RigidBody b = SampleBody();

    SECTION("follows a change of rotation") {
        b.transform.rot = Quat::FromAxisAngle({0, 0, 1}, kPi / 2);
        b.UpdateInertiaWorld();
        CheckNear(b.invInertiaTensorWorld, Mat3::Diagonal({Real(0.5), 1, Real(0.25)}));
    }
    SECTION("the local inertia is not changed") {
        b.transform.rot = GenericRot();
        b.UpdateInertiaWorld();
        CheckNear(b.invInertiaTensorLocal, SampleInvInertia());
    }
    SECTION("stays symmetric for any rotation") {
        b.transform.rot = GenericRot();
        b.UpdateInertiaWorld();
        CheckNear(b.invInertiaTensorWorld, b.invInertiaTensorWorld.Transposed());
    }
    SECTION("acts like local inertia applied in body space") {
        b.transform.rot = GenericRot();
        b.UpdateInertiaWorld();
        const Vec3 torqueWorld{1, -2, 3};
        const Vec3 viaLocal = b.transform.DirToWorld(b.invInertiaTensorLocal * b.transform.DirToLocal(torqueWorld));
        CheckNear(b.invInertiaTensorWorld * torqueWorld, viaLocal);
    }
}
