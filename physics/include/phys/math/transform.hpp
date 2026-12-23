#pragma once

#include "real.hpp"
#include "vec3.hpp"
#include "quat.hpp"


namespace phys {

    
    struct Transform{
        
        // center of mass position in world coordinates
        Vec3 pos{0,0,0};
        
        // rigid body rotation
        Quat rot{1, 0, 0, 0};

        constexpr Vec3 PointToWorld(const Vec3 &local) const{
            return pos + rot.Rotate(local);
        } 
        
        constexpr Vec3 PointToLocal(const Vec3 &world) const{
            return rot.InvRotate(world - pos);
        }

        constexpr Vec3 DirToWorld(const Vec3 &local) const{
            return rot.Rotate(local);
        }

        constexpr Vec3 DirToLocal(const Vec3 &world) const{
            return rot.InvRotate(world);
        }

    };


}