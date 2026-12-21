#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "phys/version.hpp"
#include "phys/math/vec3.hpp"
#include "phys/math/mat3.hpp"

using phys::Real;
using phys::Vec3;
using Catch::Matchers::WithinAbs;

namespace {

    // Exact component-wise comparison: use only when the result is exactly representable.
    bool Equal(Vec3 a, Vec3 b) { return a.x == b.x && a.y == b.y && a.z == b.z; }

    // Component-wise comparison with an absolute tolerance.
    void CheckNear(Vec3 actual, Vec3 expected, Real tol = Real(1e-12)) {
        CHECK_THAT(actual.x, WithinAbs(expected.x, tol));
        CHECK_THAT(actual.y, WithinAbs(expected.y, tol));
        CHECK_THAT(actual.z, WithinAbs(expected.z, tol));
    }

}

TEST_CASE("Library reports its version", "[version]") {
    const auto v = phys::version();
    CHECK(v.major == 0);
    CHECK(v.minor == 1);
    CHECK(v.patch == 0);
    CHECK(phys::versionString() == "0.1.0");
}

// ---------------------------------------------------------------- Vec3

TEST_CASE("Vec3 default-constructs to zero", "[math][vec3]") {
    const Vec3 v{};
    CHECK(v.x == 0);
    CHECK(v.y == 0);
    CHECK(v.z == 0);
}

TEST_CASE("Vec3 aggregate initialization", "[math][vec3]") {
    const Vec3 v{1, 2, 3};
    CHECK(v.x == 1);
    CHECK(v.y == 2);
    CHECK(v.z == 3);

    const Vec3 partial{5};  // remaining members use their default {0}
    CHECK(Equal(partial, {5, 0, 0}));
}

TEST_CASE("Vec3 arithmetic operators", "[math][vec3]") {
    const Vec3 a{1, 2, 3};
    const Vec3 b{4, -5, 6};

    CHECK(Equal(a + b, {5, -3, 9}));
    CHECK(Equal(a - b, {-3, 7, -3}));
    CHECK(Equal(-a, {-1, -2, -3}));
    CHECK(Equal(a * 2, {2, 4, 6}));
    CHECK(Equal(2 * a, a * 2));
    CHECK(Equal(b / 2, {2, -2.5, 3}));

    SECTION("a - b == a + (-b)") {
        CHECK(Equal(a - b, a + (-b)));
    }
}

TEST_CASE("Vec3 compound operators match binary operators", "[math][vec3]") {
    const Vec3 a{1.1, -2.3, 3.7};
    const Vec3 b{0.3, 4.9, -1.3};
    const Real s = 3.0;

    Vec3 v = a;
    SECTION("+=") { v += b; CHECK(Equal(v, a + b)); }
    SECTION("-=") { v -= b; CHECK(Equal(v, a - b)); }
    SECTION("*=") { v *= s; CHECK(Equal(v, a * s)); }
    SECTION("/=") { v /= s; CHECK(Equal(v, a / s)); }  // must be bit-identical to operator/
    SECTION("chaining returns a reference to *this") {
        (v += b) += b;
        CHECK(Equal(v, a + b + b));
    }
}

TEST_CASE("Vec3 Dot product", "[math][vec3]") {
    const Vec3 a{1, 2, 3};
    const Vec3 b{4, -5, 6};

    CHECK(Dot(a, b) == 12);           // 4 - 10 + 18
    CHECK(Dot(a, b) == Dot(b, a));    // commutative
    CHECK(Dot(a, a) == a.LenSq());

    SECTION("orthogonal vectors") {
        CHECK(Dot(Vec3{1, 0, 0}, Vec3{0, 1, 0}) == 0);
        CHECK(Dot(Vec3{1, 1, 0}, Vec3{1, -1, 0}) == 0);
    }
}

TEST_CASE("Vec3 Cross product", "[math][vec3]") {
    const Vec3 x{1, 0, 0};
    const Vec3 y{0, 1, 0};
    const Vec3 z{0, 0, 1};

    SECTION("right-handed basis") {
        CHECK(Equal(Cross(x, y), z));
        CHECK(Equal(Cross(y, z), x));
        CHECK(Equal(Cross(z, x), y));
    }

    const Vec3 a{1, 2, 3};
    const Vec3 b{-2, 5, 1};

    SECTION("known value") {
        CHECK(Equal(Cross(a, b), {-13, -7, 9}));
    }
    SECTION("anti-commutative") {
        CHECK(Equal(Cross(a, b), -Cross(b, a)));
    }
    SECTION("parallel vectors give zero") {
        CHECK(Equal(Cross(a, a), {0, 0, 0}));
        CHECK(Equal(Cross(a, a * 3), {0, 0, 0}));
    }
    SECTION("result is orthogonal to both operands") {
        const Vec3 c = Cross(a, b);
        CHECK(Dot(c, a) == 0);
        CHECK(Dot(c, b) == 0);
    }
}

TEST_CASE("Vec3 length", "[math][vec3]") {
    const Vec3 v{3, 4, 12};
    CHECK(v.LenSq() == 169);
    CHECK(v.Len() == 13);
    CHECK(Vec3{}.Len() == 0);
}

TEST_CASE("Vec3 Normalized", "[math][vec3]") {
    const Vec3 v{3, 4, 12};
    const Vec3 n = v.Normalized();

    CHECK_THAT(n.Len(), WithinAbs(1.0, 1e-15));
    CheckNear(n, {3.0 / 13, 4.0 / 13, 12.0 / 13});

    SECTION("keeps direction") {
        CheckNear(Cross(n, v), {0, 0, 0});
        CHECK(Dot(n, v) > 0);
    }
    SECTION("does not modify the original") {
        CHECK(Equal(v, {3, 4, 12}));
    }
}

TEST_CASE("Vec3 is usable at compile time", "[math][vec3]") {
    constexpr Vec3 a{1, 2, 3};
    constexpr Vec3 b{4, 5, 6};

    static_assert((a + b).x == 5);
    static_assert((a * 2).z == 6);
    static_assert(Dot(a, b) == 32);
    static_assert(Cross(a, b).x == -3);
    static_assert(a.LenSq() == 14);
    SUCCEED("static_asserts passed at compile time");
}
