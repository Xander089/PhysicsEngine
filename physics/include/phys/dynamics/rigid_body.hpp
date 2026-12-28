#pragma once

#include "phys/math/transform.hpp"
#include "phys/collision/collision.hpp"

namespace phys {

    struct RigidBody{

        // Collision
        Collider collider;
        
        // Cinematic state
        Transform transform;
        Vec3 velocity{};
        Vec3 angularVelocity{};

        // Inertia
        Real invMass{0};
        Mat3 invInertiaTensorLocal{};
        Mat3 inertiaTensorLocal{};
        Mat3 invInertiaTensorWorld{};

        // Accumulators
        Vec3 force{};
        Vec3 torque{};

        // Setup
        void InitializeInertia(Real mass, const Mat3& inertiaLocal);
        void SetStatic();
        constexpr bool IsStatic() const { return invMass == Real(0); }

        // Forces and torques (applied at each integration step)
        void ApplyForce(const Vec3 &f);                                // nel centro di massa
        void ApplyForceAtPoint(const Vec3 &f, const Vec3 &pointWorld); // + momento r × f
        void ApplyTorque(const Vec3 &t);
        void ClearAccumulators();

        // Impulses
        void ApplyImpulse(const Vec3 &j);
        void ApplyImpulseAtPoint(const Vec3 &j, const Vec3 &pointWorld);

        // Queries
        Vec3 VelocityAtPoint(const Vec3 &pointWorld) const;  // v + ω × r
        void UpdateInertiaWorld(); 
    };

    void IntegrateVelocities(RigidBody &b, const Vec3 &gravity, Real dt);
    void IntegratePositions(RigidBody &b, Real dt);
}