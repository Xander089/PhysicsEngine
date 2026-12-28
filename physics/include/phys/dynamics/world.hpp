#pragma once

#include "phys/dynamics/rigid_body.hpp"
#include <cstdint>
#include <vector>

namespace phys
{

    using BodyId = std::uint32_t;

    class World
    {
    public:
        
        explicit World(
            std::uint32_t physicsStepsPerSecond,
            std::uint32_t maxBodyCount
        );

        // rigid bodies
        BodyId CreateBody(const RigidBody &body);
        RigidBody& Body(BodyId id);
        const RigidBody& Body(BodyId id) const;
        constexpr std::size_t BodyCount() const {return rigidBodies_.size(); }

        // setup
        void SetGravity(const Vec3 &g);
        const Vec3 &Gravity() const {return gravity;}

        // simulation
        void IntegrationStepPos(Real dt);        // un singolo passo
        void IntegrationStepVel(Real dt);        // un singolo passo
        Real Update(Real frameDt); // accumulatore a passo fisso, ritorna alpha in [0,1)

        // rendering
        Transform InterpolatedTransform(BodyId id, Real alpha) const;

        // collision detection
        void ResolveContacts();
    private:
        
        // world settings
        
        // Y-up, like OpenGL, raylib and Unity
        Vec3 gravity{0, -kGravity, 0}; 
        
        // physics integration fixed step
        Real fixedDt = Real(1) / Real(60);
        
        int maxSubSteps = 8;


        std::vector<RigidBody> rigidBodies_;
        std::vector<Transform> prevState_;
        Real accumulator_ = 0;
    };

}