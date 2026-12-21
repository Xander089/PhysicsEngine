#pragma once

#include "real.hpp"
#include "mat3.hpp"

namespace phys
{

    struct Quat
    {

        Real w{1};
        Real x{0};
        Real y{0};
        Real z{0};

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

            return Mat3{a, b, c};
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
}