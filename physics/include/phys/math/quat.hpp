#pragma once

#include "real.hpp"
#include "mat3.hpp"
#include <cmath>
#include <cassert>

namespace phys
{

    struct Quat
    {

        Real w{1};
        Real x{0};
        Real y{0};
        Real z{0};

        constexpr Quat& operator+=(const Quat& other){
            w += other.w; 
            x += other.x; 
            y += other.y; 
            z += other.z;
            return *this;
        }

        constexpr Quat& operator*=(const Real value){
            w *= value; 
            x *= value; 
            y *= value; 
            z *= value;
            return *this;
        }

        constexpr Real LenSq() const {return w * w + x * x + y * y + z * z;};
        
        Real Len() const{return std::sqrt(LenSq());};
        
        Quat Normalized() const {
            auto len = Len();
            return {w / len, x / len, y / len, z / len};
        }

        static constexpr Quat Identity(){ return Quat{1, 0, 0, 0};}

        constexpr Quat Conjugate() const { return Quat{w, -x, -y, -z}; }

        // 1−(2y2 +2z2) 2xy +2zw 2xz − 2yw
        // 2xy −2zw 1−(2x2 + 2z2) 2yz + 2xw
        // 2xz +2yw 2yz −2xw 1 −(2x2 +2y2)
        constexpr Mat3 ToMat3() const
        {

            auto one = Real(1);
            auto two = Real(2);

            // Columns of the rotation matrix (the rows of the comment above).
            auto a = Vec3{
                one - two * (y * y + z * z),
                two * (x * y + z * w),
                two * (x * z - y * w)};

            auto b = Vec3{
                two * (x * y - z * w),
                one - two * (x * x + z * z),
                two * (y * z + x * w)};

            auto c = Vec3{
                two * (x * z + y * w),
                two * (y * z - x * w),
                one - two * (x * x + y * y)};

            return Mat3::FromColumns(a, b, c);
        }
        
        static inline Quat FromAxisAngle(const Vec3& axis, Real angle) {
            auto normAxis = axis.Normalized();
            auto halfAngle = angle * static_cast<Real>(0.5);
            auto sn = std::sin(halfAngle);
            auto cs = std::cos(halfAngle);
            return Quat{
                cs,
                normAxis.x * sn,
                normAxis.y * sn,
                normAxis.z * sn,
            };
        }
        
        
        constexpr Vec3 Rotate(const Vec3& V) const {
            auto u = Vec3{x ,y, z};
            auto t = Real(2) * Cross(u, V);

            // V' = V + 2w(u x V) + 2u x (u x V)
            // V' = V + w * [2*(u x V)] + u x [2*(u x V)]
            return V + w * t + Cross(u, t);
        }

        constexpr Vec3 InvRotate(const Vec3& V) const{
            return Conjugate().Rotate(V);
        }
    };

    constexpr Quat operator*(const Quat &A, const Quat &B)
    {
        return Quat{
            A.w * B.w - A.x * B.x - A.y * B.y - A.z * B.z,
            A.w * B.x + A.x * B.w + A.y * B.z - A.z * B.y,
            A.w * B.y - A.x * B.z + A.y * B.w + A.z * B.x,
            A.w * B.z + A.x * B.y - A.y * B.x + A.z * B.w};
    }

    constexpr Quat operator+(const Quat &A, const Quat &B)
    {
        return Quat{
            A.w + B.w,
            A.x + B.x,
            A.y + B.y,
            A.z + B.z
        };
    }

    constexpr Quat operator/(const Quat& Q, Real value){
        
        auto zero = static_cast<Real>(0);
        assert(value != zero);

        return Quat{
            Q.w / value,
            Q.x / value,
            Q.y / value,
            Q.z / value
        };
    }

    constexpr Quat operator*(const Quat& Q, Real value){
        return Quat{
            Q.w * value,
            Q.x * value,
            Q.y * value,
            Q.z * value
        };
    }
    
    constexpr Quat operator*(Real value, const Quat& Q){
        return Q * value;
    }

    
    inline void Integrate(Quat& Theta, const Vec3& Omega, Real dt){
        // theta' = theta + dt/2 * w * theta 
        auto W = Quat{0, Omega.x, Omega.y, Omega.z,};
        Theta+= (Real(0.5) * dt) * W * Theta;
        Theta = Theta.Normalized();
    }

    constexpr Real Dot(const Quat& A, const Quat& B){
        return A.w * B.w + A.x * B.x + A.y * B.y + A.z * B.z;
    }

    inline Quat NLerp(
        const Quat& previous, 
        const Quat& current, 
        Real alpha){

        Real sign = (Dot(current, previous) < Real(0)) ? Real(-1) : Real(1);
        Quat state = current * (sign * alpha) + previous * (Real(1) - alpha);
        return state.Normalized();
    }

}