#include "phys/dynamics/world.hpp"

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

void World::IntegrationStep(Real dt)
{
    for(std::size_t i = 0; i < BodyCount(); i++){
        auto& rb = rigidBodies_[i];
        prevState_[i] = rb.transform;
        IntegrateVelocities(rb, gravity, dt);
        IntegratePositions(rb, dt);
    }
}

Real World::Update(Real frameDt)
{
    accumulator_+= frameDt;

    int iterationSteps = 0;
    while (accumulator_ >= fixedDt 
        && ++iterationSteps <= maxSubSteps) // to avoid spiral of death
    {
            IntegrationStep(fixedDt);
            accumulator_ -= fixedDt;
    }
    
    Real alpha = accumulator_ / fixedDt;
    return alpha;

}
