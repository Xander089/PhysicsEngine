#pragma once

#include "phys/math/transform.hpp"

namespace phys {    

    enum class ShapeType { Sphere, Box };

    struct Collider {
        
        ShapeType type{ShapeType::Sphere};

        Vec3 halfExtents{};
        Real radius{1};
        
        // Static friction coefficient
        Real uS{0};
        
        // Kinetic friction coefficient
        Real uK{0};

        // Restitution coefficient. 0 inelastic - 1 elastic.
        Real e{0};

        static constexpr Collider Sphere(Real radius) {
            Collider c;
            c.type = ShapeType::Sphere;
            c.radius = radius;
            return c;
        }

        static constexpr Collider Box(const Vec3& halfExtents) {
            Collider c;
            c.type = ShapeType::Box;
            c.halfExtents = halfExtents;
            return c;
        }
    };

    /** 
     * axis-aligned bounding box
    */
    struct AABB { 
        
        // Bounding box minimum corner
        Vec3 min; 
        
        // Bounding box maximum corner
        Vec3 max; 
    };

    constexpr bool Overlaps(
        const AABB& a, 
        const AABB& b) {
        return a.min.x <= b.max.x && b.min.x <= a.max.x
            && a.min.y <= b.max.y && b.min.y <= a.max.y
            && a.min.z <= b.max.z && b.min.z <= a.max.z;
    }

    /**
     * Computes the surrounding AABB of a given Box
     * @param t the body transform
     * @param h the body half extents
     */
    inline AABB ComputeBoxAabb(
        const Transform& t, 
        const Vec3& h) {

        const Mat3 R = t.rot.ToMat3();
        const Vec3 e{
            std::abs(R.cols[0].x) * h.x + std::abs(R.cols[1].x) * h.y + std::abs(R.cols[2].x) * h.z,
            std::abs(R.cols[0].y) * h.x + std::abs(R.cols[1].y) * h.y + std::abs(R.cols[2].y) * h.z,
            std::abs(R.cols[0].z) * h.x + std::abs(R.cols[1].z) * h.y + std::abs(R.cols[2].z) * h.z};
        return {t.pos - e, t.pos + e};
    }

    /**
     * Computes the surrounding AABB of a given Sphere
     * @param t the sphere transform
     * @param radius the sphere radius
     */
    inline AABB ComputeSphereAabb(const Transform& t, const Real radius) {
        Vec3 r{radius, radius, radius};
        return {t.pos - r, t.pos + r};
    }

    inline AABB ComputeAabb(const Collider& c, const Transform& t) {
        return c.type == ShapeType::Box
        ? ComputeBoxAabb(t, c.halfExtents)
        : ComputeSphereAabb(t, c.radius);
}

}