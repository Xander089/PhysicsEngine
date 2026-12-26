#include "../math/test_helpers.hpp"

#include "phys/dynamics/inertia.hpp"

using namespace phys;
using namespace phys::test;
using Catch::Matchers::WithinAbs;

namespace {

    // The off-diagonal entries of an inertia tensor in its principal frame are zero.
    void CheckDiagonal(const Mat3& I) {
        CHECK(I.cols[0].y == 0);
        CHECK(I.cols[0].z == 0);
        CHECK(I.cols[1].x == 0);
        CHECK(I.cols[1].z == 0);
        CHECK(I.cols[2].x == 0);
        CHECK(I.cols[2].y == 0);
    }

    Vec3 DiagonalOf(const Mat3& I) { return {I.cols[0].x, I.cols[1].y, I.cols[2].z}; }

    constexpr bool Near(Real a, Real b, Real tol = Real(1e-12)) {
        return (a > b ? a - b : b - a) <= tol;
    }

}

TEST_CASE("InertiaSphere", "[dynamics][inertia]") {
    SECTION("known value: 2/5 m r^2 on every axis") {
        CheckNear(InertiaSphere(5, 1), Mat3::Diagonal({2, 2, 2}));
        CheckNear(InertiaSphere(1, 2), Mat3::Diagonal({1.6, 1.6, 1.6}));
    }
    SECTION("is diagonal and isotropic") {
        const Mat3 I = InertiaSphere(3, Real(0.7));
        CheckDiagonal(I);
        CHECK(I.cols[0].x == I.cols[1].y);
        CHECK(I.cols[1].y == I.cols[2].z);
    }
    SECTION("scales linearly with mass and with the square of the radius") {
        const Real base = InertiaSphere(1, 1).cols[0].x;
        CHECK_THAT(InertiaSphere(3, 1).cols[0].x, WithinAbs(3 * base, 1e-12));
        CHECK_THAT(InertiaSphere(1, 3).cols[0].x, WithinAbs(9 * base, 1e-12));
    }
}

TEST_CASE("InertiaBox", "[dynamics][inertia]") {
    SECTION("known value: unit cube (half extents 1) of mass 3") {
        // m/3 * (1 + 1) = 2 on every axis
        CheckNear(InertiaBox(3, {1, 1, 1}), Mat3::Diagonal({2, 2, 2}));
    }
    SECTION("known value: box with half extents (1, 2, 3) and mass 3") {
        // Ixx = 4 + 9, Iyy = 1 + 9, Izz = 1 + 4
        CheckNear(InertiaBox(3, {1, 2, 3}), Mat3::Diagonal({13, 10, 5}));
    }
    SECTION("agrees with the full-size formula m/12 (h^2 + d^2)") {
        const Real m = 2;
        const Vec3 half{Real(0.5), Real(1.5), Real(0.25)};
        const Vec3 size = 2 * half;
        const Vec3 expected{
            m / 12 * (size.y * size.y + size.z * size.z),
            m / 12 * (size.x * size.x + size.z * size.z),
            m / 12 * (size.x * size.x + size.y * size.y)};
        CheckNear(DiagonalOf(InertiaBox(m, half)), expected);
    }
    SECTION("is diagonal") {
        CheckDiagonal(InertiaBox(2, {1, 2, 3}));
    }
    SECTION("a cube is isotropic") {
        const Mat3 I = InertiaBox(2, {Real(0.5), Real(0.5), Real(0.5)});
        CHECK(I.cols[0].x == I.cols[1].y);
        CHECK(I.cols[1].y == I.cols[2].z);
    }
    SECTION("the largest moment is about the shortest axis") {
        // x is the shortest side, z the longest.
        const Vec3 d = DiagonalOf(InertiaBox(2, {1, 2, 3}));
        CHECK(d.x > d.y);
        CHECK(d.y > d.z);
    }
    SECTION("scales linearly with mass and with the square of the size") {
        const Vec3 half{1, 2, 3};
        const Vec3 base = DiagonalOf(InertiaBox(1, half));
        CheckNear(DiagonalOf(InertiaBox(4, half)), 4 * base);
        CheckNear(DiagonalOf(InertiaBox(1, 2 * half)), 4 * base);
    }
    SECTION("a sphere inscribed in a cube of the same mass has less inertia") {
        CHECK(InertiaSphere(1, 1).cols[0].x < InertiaBox(1, {1, 1, 1}).cols[0].x);
    }
}

TEST_CASE("Inertia functions are usable at compile time", "[dynamics][inertia]") {
    static_assert(Near(InertiaSphere(5, 1).cols[0].x, 2));
    static_assert(Near(InertiaBox(3, {1, 2, 3}).cols[0].x, 13));
    static_assert(Near(InertiaBox(3, {1, 2, 3}).cols[2].z, 5));
}
