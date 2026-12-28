#include "phys/dynamics/world.hpp"

#include <cassert>
#include <cmath>

using namespace phys;

World::World(
    std::uint32_t physicsStepsPerSecond,
    std::uint32_t maxBodyCount
)
{
    fixedDt = Real(1) / Real(physicsStepsPerSecond);
    rigidBodies_.reserve(maxBodyCount);
    prevState_.reserve(maxBodyCount);
}

BodyId World::CreateBody(const RigidBody &body)
{
    rigidBodies_.emplace_back(body);
    prevState_.emplace_back(body.transform);
    return static_cast<BodyId>(rigidBodies_.size() - 1);
}

RigidBody& World::Body(BodyId id)
{
    assert(id < rigidBodies_.size());
    return rigidBodies_[id];
}

const RigidBody& World::Body(BodyId id) const
{
    assert(id < rigidBodies_.size());
    return rigidBodies_[id];
}

void World::SetGravity(const Vec3 &g)
{
    gravity = g;
}

void World::IntegrationStepPos(Real dt)
{
    for(auto& rb : rigidBodies_) IntegratePositions(rb, dt);
}

void World::IntegrationStepVel(Real dt)
{
    for(std::size_t i = 0; i < BodyCount(); i++){
        auto& rb = rigidBodies_[i];
        prevState_[i] = rb.transform;
        IntegrateVelocities(rb, gravity, dt);
    }
}

Real World::Update(Real frameDt)
{
    accumulator_+= frameDt;

    int iterationSteps = 0;
    while (accumulator_ >= fixedDt 
        && ++iterationSteps <= maxSubSteps) // to avoid spiral of death
    {
            IntegrationStepVel(fixedDt);
            IntegrationStepPos(fixedDt);
            accumulator_ -= fixedDt;
    }
    
    // limits accumlator to its remainder with fixedDt so that alpha stays in [0,1).
    if (accumulator_ >= fixedDt)
        accumulator_ = std::fmod(accumulator_, fixedDt);

    Real alpha = accumulator_ / fixedDt;
    return alpha;

}

Transform World::InterpolatedTransform(BodyId id, Real alpha) const
{
    assert(id < BodyCount());
    Real complement = Real(1) - alpha;
    Transform t;
    t.pos = rigidBodies_[id].transform.pos * alpha + prevState_[id].pos * complement;
    t.rot = NLerp(prevState_[id].rot, rigidBodies_[id].transform.rot, alpha);
    return t;
}

void phys::World::ResolveContacts()
{
    // 1. Broadphase: coarse collision detection
    
    // 2. Narrowphase: find actual collisions and generate contacts

    // 3. Resolve collisions
}
