#pragma once
#include "real.hpp"
#include "vec3.hpp"
#include <array>

namespace phys {


    struct Mat3
    {
        std::array<Vec3, 3> cols;
  
    };
    
    constexpr Vec3 operator*(const Mat3& M, const Vec3& V){
        return V.x * M.cols[0] + V.y * M.cols[1] + V.z * M.cols[2];
    }

    constexpr Mat3 operator*(const Mat3& A, const Mat3& B){
        
        return Mat3{A * B.cols[0], A * B.cols[1], A * B.cols[2]};
    }


    static constexpr Mat3 Identity(){
        
        auto a = Vec3{1, 0, 0};
        auto b = Vec3{0, 1, 0};
        auto c = Vec3{0, 0, 1};

        return Mat3{a, b, c};
    }

    static constexpr Mat3 Diagonal(const Vec3& V){
        
        auto a = Vec3{V.x, 0, 0};
        auto b = Vec3{0, V.y, 0};
        auto c = Vec3{0, 0, V.z};

        return Mat3{a, b, c};
    }

    static constexpr Mat3 FromColumns(const Vec3& A, const Vec3& B, const Vec3& C){
        return Mat3{A, B, C};
    }

    
}