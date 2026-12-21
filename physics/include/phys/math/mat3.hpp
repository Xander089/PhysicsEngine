#pragma once
#include "real.hpp"
#include "vec3.hpp"
#include <array>
#include <cassert>

namespace phys
{

    struct Mat3
    {
        std::array<Vec3, 3> cols;

        static constexpr Mat3 Identity()
        {

            auto a = Vec3{1, 0, 0};
            auto b = Vec3{0, 1, 0};
            auto c = Vec3{0, 0, 1};

            return Mat3{a, b, c};
        }

        static constexpr Mat3 Zero()
        {
            auto a = Vec3{0, 0, 0};
            auto b = Vec3{0, 0, 0};
            auto c = Vec3{0, 0, 0};

            return Mat3{a, b, c};
        }

        static constexpr Mat3 Diagonal(const Vec3 &V)
        {

            auto a = Vec3{V.x, 0, 0};
            auto b = Vec3{0, V.y, 0};
            auto c = Vec3{0, 0, V.z};

            return Mat3{a, b, c};
        }

        static constexpr Mat3 FromColumns(const Vec3 &A, const Vec3 &B, const Vec3 &C)
        {
            return Mat3{A, B, C};
        }

        static constexpr Mat3 Skew(const Vec3& V)
        {
            auto a = Vec3{0, V.z, -V.y};
            auto b = Vec3{-V.z, 0, V.x};
            auto c = Vec3{V.y, -V.x, 0};
            
            return Mat3{a, b, c};
        }

        constexpr Real Det() const{ return Dot(cols[0], Cross(cols[1], cols[2])); }


        constexpr Mat3 Transposed() const{
            
            auto a = Vec3{cols[0].x, cols[1].x, cols[2].x};
            auto b = Vec3{cols[0].y, cols[1].y, cols[2].y};
            auto c = Vec3{cols[0].z, cols[1].z, cols[2].z};

            return Mat3{a,b,c};
        }

        private:

        constexpr bool Singular(Real det) const { 
            auto detSq = det * det;
            auto toleranceSq = phys::kTolerance * phys::kTolerance;
            return detSq <= toleranceSq * cols[0].LenSq() * cols[1].LenSq() * cols[2].LenSq(); 
        }

        public:

        constexpr bool Singular() const {  return Singular(Det()); }

        
        constexpr Mat3 Inv() const{
            
            auto c1_cross_c2 = Cross(cols[1], cols[2]);
            auto det = Dot(cols[0], c1_cross_c2);
            
            assert(!Singular(det));
            auto reciprocalDet = Real(1) / det;
            auto row0 = c1_cross_c2 * reciprocalDet;
            auto row1 = Cross(cols[2], cols[0]) * reciprocalDet;
            auto row2 = Cross(cols[0], cols[1]) * reciprocalDet;

            return Mat3{
                Vec3{row0.x, row1.x, row2.x},
                Vec3{row0.y, row1.y, row2.y},
                Vec3{row0.z, row1.z, row2.z},
            };

        }
    };

    constexpr Vec3 operator*(const Mat3 &M, const Vec3 &V)
    {
        return V.x * M.cols[0] + V.y * M.cols[1] + V.z * M.cols[2];
    }

    constexpr Mat3 operator*(const Mat3 &A, const Mat3 &B)
    {
        return Mat3{A * B.cols[0], A * B.cols[1], A * B.cols[2]};
    }

    constexpr Mat3 operator+(const Mat3 &A, const Mat3 &B)
    {
        return Mat3{
            A.cols[0] + B.cols[0], 
            A.cols[1] + B.cols[1], 
            A.cols[2] + B.cols[2]
        };
    }

    constexpr Mat3 operator-(const Mat3 &A, const Mat3 &B)
    {
        return Mat3{
            A.cols[0] - B.cols[0], 
            A.cols[1] - B.cols[1], 
            A.cols[2] - B.cols[2]
        };
    }

    constexpr Mat3 operator*(Real value, const Mat3 &A)
    {
        return Mat3{
            A.cols[0] * value, 
            A.cols[1] * value, 
            A.cols[2] * value
        };
    }

    constexpr Mat3 operator*(const Mat3 &A, Real value)
    {
        return  value * A;
    }

    constexpr Mat3 operator/(const Mat3 &A, Real value)
    {
        
        assert(value != 0.0);
        
        return Mat3{
            A.cols[0] / value, 
            A.cols[1] / value, 
            A.cols[2] / value
        };
    }

}