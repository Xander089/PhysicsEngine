#include "../math/test_helpers.hpp"

#include "phys/dynamics/inertia.hpp"
#include "phys/dynamics/rigid_body.hpp"

#include <cmath>

using namespace phys;
using namespace phys::test;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace {

    constexpr Real kPi = Real(3.141592653589793238462643383279502884);
    const Vec3 kDown{0, -kGravity, 0};

    // Mass 2, principal moments 1, 2, 4 (inverse 1, 0.5, 0.25).
    RigidBody SampleBody() {
        RigidBody b;
        b.InitializeInertia(2, Mat3::Diagonal({1, 2, 4}));
        return b;
    }

    // One full step without contacts: velocities first, then positions.
    void Step(RigidBody& b, const Vec3& gravity, Real dt) {
        IntegrateVelocities(b, gravity, dt);
        IntegratePositions(b, dt);
    }

    Real KineticEnergyRot(const RigidBody& b) {
        const Vec3 w = b.transform.DirToLocal(b.angularVelocity);
        return Real(0.5) * Dot(w, b.inertiaTensorLocal * w);
    }

    Vec3 AngularMomentum(const RigidBody& b) {
        const Vec3 w = b.transform.DirToLocal(b.angularVelocity);
        return b.transform.DirToWorld(b.inertiaTensorLocal * w);
    }

}

TEST_CASE("IntegrateVelocities: linear part", "[dynamics][integration]") {
    SECTION("gravity accelerates independently of mass") {
        RigidBody light;
        light.InitializeInertia(1, Mat3::Identity());
        RigidBody heavy;
        heavy.InitializeInertia(100, Mat3::Identity());

        IntegrateVelocities(light, kDown, Real(0.1));
        IntegrateVelocities(heavy, kDown, Real(0.1));
        CheckNear(light.velocity, {0, -kGravity * Real(0.1), 0});
        CheckNear(heavy.velocity, light.velocity);
    }
    SECTION("a force accelerates by F / m") {
        RigidBody b = SampleBody();
        b.ApplyForce({4, 0, 0});
        IntegrateVelocities(b, {}, Real(0.5));
        CheckNear(b.velocity, {1, 0, 0});
    }
    SECTION("gravity and forces add up") {
        RigidBody b = SampleBody();
        b.ApplyForce({0, 2 * 2 * kGravity, 0});  // twice the weight, upwards
        IntegrateVelocities(b, kDown, 1);
        CheckNear(b.velocity, {0, kGravity, 0});
    }
    SECTION("does not move the body") {
        RigidBody b = SampleBody();
        b.transform.pos = {1, 2, 3};
        b.ApplyForce({4, 0, 0});
        IntegrateVelocities(b, kDown, Real(0.5));
        CHECK(Equal(b.transform.pos, {1, 2, 3}));
        CHECK(Equal(b.transform.rot, Quat::Identity()));
    }
}

TEST_CASE("IntegrateVelocities: angular part", "[dynamics][integration]") {
    SECTION("a torque about a principal axis accelerates by invI * tau") {
        RigidBody b = SampleBody();
        b.ApplyTorque({0, 0, 2});
        IntegrateVelocities(b, {}, Real(0.5));
        // invI_zz = 0.25
        CheckNear(b.angularVelocity, {0, 0, Real(0.25)});
    }
    SECTION("the torque uses the world inertia of a rotated body") {
        RigidBody b = SampleBody();
        b.transform.rot = Quat::FromAxisAngle({0, 0, 1}, kPi / 2);
        b.UpdateInertiaWorld();
        b.ApplyTorque({2, 0, 0});  // world X is the body's Y axis: invI = 0.5
        IntegrateVelocities(b, {}, 1);
        CheckNear(b.angularVelocity, {1, 0, 0});
    }
    SECTION("no gyroscopic effect when spinning about a principal axis") {
        RigidBody b = SampleBody();
        b.angularVelocity = {0, 3, 0};
        IntegrateVelocities(b, {}, Real(0.1));
        CheckNear(b.angularVelocity, {0, 3, 0});
    }
    SECTION("no gyroscopic effect for an isotropic body") {
        RigidBody b;
        b.InitializeInertia(1, InertiaSphere(1, 1));
        b.angularVelocity = {1, -2, 3};
        IntegrateVelocities(b, {}, Real(0.1));
        CheckNear(b.angularVelocity, {1, -2, 3});
    }
    SECTION("the gyroscopic term changes omega off a principal axis") {
        RigidBody b = SampleBody();
        b.angularVelocity = {1, 1, 0};
        IntegrateVelocities(b, {}, Real(0.1));
        // omega x (I omega) = (1,1,0) x (1,2,0) = (0,0,1); -invI_zz * 1 * dt = -0.025
        CheckNear(b.angularVelocity, {1, 1, Real(-0.025)});
    }
}

TEST_CASE("IntegratePositions", "[dynamics][integration]") {
    SECTION("moves the position by v * dt") {
        RigidBody b = SampleBody();
        b.transform.pos = {1, 2, 3};
        b.velocity = {2, 0, -4};
        IntegratePositions(b, Real(0.5));
        CheckNear(b.transform.pos, {2, 2, 1});
    }
    SECTION("does not change the velocities") {
        RigidBody b = SampleBody();
        b.velocity = {2, 0, -4};
        b.angularVelocity = {0, 0, 1};
        IntegratePositions(b, Real(0.5));
        CHECK(Equal(b.velocity, {2, 0, -4}));
        CHECK(Equal(b.angularVelocity, {0, 0, 1}));
    }
    SECTION("constant omega for 1 s: 90 degrees about Z") {
        RigidBody b = SampleBody();
        b.angularVelocity = {0, 0, kPi / 2};
        for (int s = 0; s < 1000; ++s) IntegratePositions(b, Real(1e-3));
        CHECK_THAT(std::abs(Dot(b.transform.rot, Quat::FromAxisAngle({0, 0, 1}, kPi / 2))),
                   WithinAbs(1.0, 1e-9));
        CHECK_THAT(b.transform.rot.Len(), WithinAbs(1.0, 1e-12));
    }
    SECTION("updates the world inertia after rotating") {
        RigidBody b = SampleBody();
        b.angularVelocity = {0, 0, kPi / 2};
        for (int s = 0; s < 1000; ++s) IntegratePositions(b, Real(1e-3));
        // 90 degrees about Z swaps the X and Y moments.
        CheckNear(b.invInertiaTensorWorld, Mat3::Diagonal({Real(0.5), 1, Real(0.25)}), 1e-6);
    }
}

TEST_CASE("Integration skips static bodies", "[dynamics][integration]") {
    RigidBody b = SampleBody();
    b.transform.pos = {1, 2, 3};
    b.SetStatic();
    b.ApplyForce({100, 0, 0});
    b.ApplyTorque({0, 100, 0});

    SECTION("gravity and forces do not accelerate it") {
        IntegrateVelocities(b, kDown, Real(0.1));
        CHECK(Equal(b.velocity, {0, 0, 0}));
        CHECK(Equal(b.angularVelocity, {0, 0, 0}));
    }
    SECTION("it does not move even with a velocity set by hand") {
        b.velocity = {1, 0, 0};
        b.angularVelocity = {0, 0, 1};
        IntegratePositions(b, Real(0.1));
        CHECK(Equal(b.transform.pos, {1, 2, 3}));
        CHECK(Equal(b.transform.rot, Quat::Identity()));
    }
}

TEST_CASE("Free fall", "[dynamics][integration]") {
    const int n = 1000;
    const Real dt = Real(1) / n;  // 1 s in total

    RigidBody b = SampleBody();
    b.transform.pos = {0, 100, 0};
    for (int s = 0; s < n; ++s) Step(b, kDown, dt);

    SECTION("velocity is exactly g t") {
        CheckNear(b.velocity, {0, -kGravity, 0}, 1e-9);
    }
    SECTION("position matches semi-implicit Euler: g dt^2 n (n + 1) / 2") {
        const Real drop = kGravity * dt * dt * n * (n + 1) / 2;
        CheckNear(b.transform.pos, {0, 100 - drop, 0}, 1e-9);
    }
    SECTION("position is close to 1/2 g t^2, with an error of order dt") {
        const Real exact = 100 - Real(0.5) * kGravity;
        CHECK_THAT(b.transform.pos.y, WithinAbs(exact, kGravity * dt));
    }
    SECTION("no rotation appears") {
        CHECK(Equal(b.angularVelocity, {0, 0, 0}));
        CHECK(Equal(b.transform.rot, Quat::Identity()));
    }
}

TEST_CASE("Torque-free rotation", "[dynamics][integration]") {
    const Real dt = Real(1e-3);
    const int n = 10000;  // 10 s

    SECTION("about a principal axis omega stays constant") {
        RigidBody b = SampleBody();
        b.angularVelocity = {0, 0, 2};
        for (int s = 0; s < n; ++s) Step(b, {}, dt);
        CheckNear(b.angularVelocity, {0, 0, 2}, 1e-9);
    }

    // A body with distinct moments spun almost exactly about its intermediate axis.
    RigidBody b;
    b.InitializeInertia(1, Mat3::Diagonal({1, 2, 3}));
    b.angularVelocity = {Real(0.01), 2, 0};

    const Real energy0 = KineticEnergyRot(b);
    const Vec3 momentum0 = AngularMomentum(b);
    Real minLocalOmegaY = 2;
    for (int s = 0; s < n; ++s) {
        Step(b, {}, dt);
        minLocalOmegaY = std::min(minLocalOmegaY, b.transform.DirToLocal(b.angularVelocity).y);
    }

    SECTION("angular momentum is conserved, up to integration error") {
        CHECK((AngularMomentum(b) - momentum0).Len() < Real(0.01) * momentum0.Len());
    }
    SECTION("rotational energy is conserved, up to integration error") {
        CHECK_THAT(KineticEnergyRot(b), WithinRel(energy0, 0.01));
    }
    SECTION("rotation about the intermediate axis is unstable: the body flips (Dzhanibekov)") {
        // In body space, omega_y goes from +2 to about -2.
        CHECK(minLocalOmegaY < Real(-1.9));
    }
}
