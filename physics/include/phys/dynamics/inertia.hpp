#pragma once 

#include "phys/math/mat3.hpp"

namespace phys {
    
    constexpr Mat3 InertiaSphere(Real mass, Real radius){
        
        assert(mass > Real(0));
        assert(radius > Real(0));
        
        auto inertiaMoment = 
        Real(2) / Real(5) 
        * mass 
        * radius * radius;
        
        return inertiaMoment * Mat3::Identity();
    }
    
    constexpr Mat3 InertiaBox(
        Real mass, 
        const Vec3 &halfExtents){
        
        assert(mass > Real(0));
        
        // half extents
        auto hw = halfExtents.x;
        auto hh = halfExtents.y;
        auto hd = halfExtents.z;

        assert(hw > Real(0));
        assert(hh > Real(0));
        assert(hd > Real(0));
        
        // Moments of inertia
        auto coeff = Real(1)/Real(3) * mass;
        auto Ixx = coeff * (hh*hh + hd*hd);
        auto Iyy = coeff * (hw*hw + hd*hd);
        auto Izz = coeff * (hw*hw + hh*hh);
        
        return Mat3::Diagonal({Ixx, Iyy, Izz});
    }
}