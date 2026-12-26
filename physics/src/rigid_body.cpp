#include "phys/dynamics/rigid_body.hpp"

using namespace phys;

void RigidBody::ApplyForce(const Vec3 &f)
{
    force+= f;
}

void RigidBody::ApplyForceAtPoint(const Vec3 &f, const Vec3 &pointWorld)
{
    ApplyForce(f);
    
    if(pointWorld == transform.pos){ return; }
    
    torque+= Cross(pointWorld - transform.pos, f);
}

void RigidBody::ApplyTorque(const Vec3 &t)
{
    torque+=t;
}

void RigidBody::ClearAccumulators()
{
    force = Vec3{};
    torque = Vec3{};
}

void RigidBody::ApplyImpulse(const Vec3 &j)
{
    velocity+= invMass * j;

}

void RigidBody::ApplyImpulseAtPoint(const Vec3 &j, const Vec3 &pointWorld)
{
    ApplyImpulse(j);
    if(pointWorld == transform.pos){ return; }
    angularVelocity+= invInertiaTensorWorld * Cross(pointWorld - transform.pos, j);
}

Vec3 RigidBody::VelocityAtPoint(const Vec3 &pointWorld) const
{
    return velocity + Cross(angularVelocity, pointWorld - transform.pos);
}

void RigidBody::UpdateInertiaWorld()
{
    Mat3 R = transform.rot.ToMat3();
    invInertiaTensorWorld = R * invInertiaTensorLocal * R.Transposed();
}

void RigidBody::InitializeInertia(Real mass, const Mat3 &inertiaLocal)
{
    assert(mass != Real(0));
    assert(inertiaLocal.Det() != Real(0));
    invMass = Real(1) / mass;
    inertiaTensorLocal = inertiaLocal;
    invInertiaTensorLocal = inertiaLocal.Inv();
    UpdateInertiaWorld();
}

void RigidBody::  SetStatic()
{
    invMass = Real(0);
    invInertiaTensorLocal = Mat3::Zero();
    invInertiaTensorWorld = Mat3::Zero();
    inertiaTensorLocal = Mat3::Zero();
}

void phys::IntegrateVelocities(
    RigidBody &b, 
    const Vec3 &gravity, 
    Real dt)
{
    if(b.IsStatic()) return;
    
    // velocity integration
    b.velocity+= (gravity + b.force * b.invMass) * dt;

    // gyroscopic component
    Vec3 wLocal = b.transform.DirToLocal(b.angularVelocity);
    Vec3 gyroLocal = Cross(wLocal, b.inertiaTensorLocal * wLocal);
    Vec3 gyroWorld = b.transform.DirToWorld(gyroLocal);
    
    // angular velocity integration
    b.angularVelocity+= b.invInertiaTensorWorld * (b.torque - gyroWorld) * dt;

}

void phys::IntegratePositions(RigidBody &b, Real dt)
{
    if (b.IsStatic()) return;
    
    // position
    b.transform.pos += b.velocity * dt;

    // rotation
    Integrate(b.transform.rot, b.angularVelocity, dt);
    b.UpdateInertiaWorld();
}
