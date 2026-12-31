#pragma once

#include "real.hpp"
#include <cmath>
#include <cstdint>

namespace phys
{

    struct Vec3
    {

        constexpr Real LenSq() const { return x * x + y * y + z * z; }

        Real Len() const { return std::sqrt(LenSq()); }

        Vec3 Normalized() const
        {
            auto l = Len();
            return {x / l, y / l, z / l};
        }
        
        static constexpr Vec3 Zero() { return Vec3{}; };

        constexpr Vec3 operator-() const { return {-x, -y, -z}; }

        constexpr Vec3 &operator+=(Vec3 other)
        {
            x += other.x;
            y += other.y;
            z += other.z;
            return *this;
        }

        constexpr Vec3 &operator-=(Vec3 other)
        {
            x -= other.x;
            y -= other.y;
            z -= other.z;
            return *this;
        }

        constexpr Vec3 &operator*=(Real value)
        {
            x *= value;
            y *= value;
            z *= value;
            return *this;
        }

        constexpr Vec3 &operator/=(Real value)
        {

            x /= value;
            y /= value;
            z /= value;

            return *this;
        }
        
        constexpr Real operator[](std::size_t i) const { return i == 0 ? x : i == 1 ? y : z; }

        Real x{0};
        Real y{0};
        Real z{0};
    };

    constexpr bool operator==(Vec3 A, Vec3 B){
        return A.x == B.x && A.y == B.y && A.z == B.z;
    }

    constexpr Vec3 operator+(Vec3 A, Vec3 B) { return {A.x + B.x, A.y + B.y, A.z + B.z}; }
    constexpr Vec3 operator-(Vec3 A, Vec3 B) { return {A.x - B.x, A.y - B.y, A.z - B.z}; }

    constexpr Vec3 operator*(Vec3 A, Real value) { return {A.x * value, A.y * value, A.z * value}; }
    constexpr Vec3 operator*(Real value, Vec3 A) { return A * value; }

    constexpr Vec3 operator/(Vec3 A, Real value) { return {A.x / value, A.y / value, A.z / value}; }

    constexpr Real Dot(Vec3 A, Vec3 B) { return A.x * B.x + A.y * B.y + A.z * B.z; }

    constexpr Vec3 Cross(Vec3 A, Vec3 B)
    {
        return Vec3{
            A.y * B.z - A.z * B.y,
            A.z * B.x - A.x * B.z,
            A.x * B.y - A.y * B.x};
    }

}
