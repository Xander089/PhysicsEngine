#pragma once

// Shared helpers for the math unit tests.

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "phys/math/mat3.hpp"
#include "phys/math/quat.hpp"
#include "phys/math/real.hpp"
#include "phys/math/vec3.hpp"
#include "phys/math/transform.hpp"

#include <cstddef>

namespace phys::test {

    // Exact component-wise comparison: use only when the result is exactly representable.
    inline bool Equal(Vec3 a, Vec3 b) { return a.x == b.x && a.y == b.y && a.z == b.z; }

    // Component-wise comparison with an absolute tolerance.
    inline void CheckNear(Vec3 actual, Vec3 expected, Real tol = Real(1e-12)) {
        CHECK_THAT(actual.x, Catch::Matchers::WithinAbs(expected.x, tol));
        CHECK_THAT(actual.y, Catch::Matchers::WithinAbs(expected.y, tol));
        CHECK_THAT(actual.z, Catch::Matchers::WithinAbs(expected.z, tol));
    }

    inline bool Equal(const Mat3& a, const Mat3& b) {
        return Equal(a.cols[0], b.cols[0]) && Equal(a.cols[1], b.cols[1]) && Equal(a.cols[2], b.cols[2]);
    }

    inline void CheckNear(const Mat3& actual, const Mat3& expected, Real tol = Real(1e-12)) {
        for (std::size_t i = 0; i < 3; ++i) {
            CheckNear(actual.cols[i], expected.cols[i], tol);
        }
    }

    inline bool Equal(const Quat& a, const Quat& b) {
        return a.w == b.w && a.x == b.x && a.y == b.y && a.z == b.z;
    }

    inline void CheckNear(const Quat& actual, const Quat& expected, Real tol = Real(1e-12)) {
        CHECK_THAT(actual.w, Catch::Matchers::WithinAbs(expected.w, tol));
        CHECK_THAT(actual.x, Catch::Matchers::WithinAbs(expected.x, tol));
        CHECK_THAT(actual.y, Catch::Matchers::WithinAbs(expected.y, tol));
        CHECK_THAT(actual.z, Catch::Matchers::WithinAbs(expected.z, tol));
    }

    // Non-symmetric test matrix (stored by columns). As rows it reads:
    //   | 2 0 1 |
    //   | 1 3 0 |
    //   | 0 1 4 |      det = 25
    inline Mat3 SampleM() { return Mat3::FromColumns({2, 1, 0}, {0, 3, 1}, {1, 0, 4}); }

    // Another non-symmetric matrix, rows:
    //   | 1 2 0 |
    //   | 0 1 3 |
    //   | 4 0 1 |      det = 25
    inline Mat3 SampleN() { return Mat3::FromColumns({1, 0, 4}, {2, 1, 0}, {0, 3, 1}); }

}
