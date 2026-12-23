#include "test_helpers.hpp"

#include <cmath>

using namespace phys;
using namespace phys::test;
using Catch::Matchers::WithinAbs;

TEST_CASE("Quat Normalized", "[math][quat]") {
    const Quat q{1, 2, 3, 4};
    const Quat n = q.Normalized();

    CHECK_THAT(n.Len(), WithinAbs(1.0, 1e-15));

    const Real len = std::sqrt(Real(30));
    CheckNear(n, {1 / len, 2 / len, 3 / len, 4 / len});
}

TEST_CASE("Unit Quat times its conjugate is the identity", "[math][quat]") {
    const Quat q = Quat{1, 2, 3, 4}.Normalized();
    const Quat identity{1, 0, 0, 0};

    CheckNear(q * q.Conjugate(), identity);
    CheckNear(q.Conjugate() * q, identity);
}

TEST_CASE("Quat ToMat3 of the identity", "[math][quat]") {
    // A default-constructed Quat is the identity rotation.
    CHECK(Equal(Quat{}.ToMat3(), Mat3::Identity()));
}

namespace {

    constexpr Real kPi = Real(3.141592653589793238462643383279502884);

    // q and -q are the same rotation: compare up to sign.
    void CheckSameRotation(const Quat& a, const Quat& b, Real tol = Real(1e-12)) {
        CHECK_THAT(std::abs(Dot(a, b)), WithinAbs(1.0, tol));
    }

    // A generic unit quaternion, not aligned with any axis.
    Quat SampleQ() { return Quat::FromAxisAngle({1, -2, 3}, Real(0.7)); }

}

TEST_CASE("Quat Identity", "[math][quat]") {
    CHECK(Equal(Quat::Identity(), Quat{1, 0, 0, 0}));
    CHECK(Equal(Quat::Identity(), Quat{}));

    const Quat q{1, 2, 3, 4};
    CHECK(Equal(Quat::Identity() * q, q));
    CHECK(Equal(q * Quat::Identity(), q));
}

TEST_CASE("Quat LenSq", "[math][quat]") {
    CHECK(Quat{1, 2, 3, 4}.LenSq() == 30);
    CHECK(Quat::Identity().LenSq() == 1);
}

TEST_CASE("Quat arithmetic operators", "[math][quat]") {
    const Quat a{1, 2, 3, 4};
    const Quat b{5, -6, 7, -8};

    SECTION("+ adds component-wise") {
        CHECK(Equal(a + b, {6, -4, 10, -4}));
        // Each component on its own: catches mixed-up components.
        CHECK(Equal(Quat{1, 0, 0, 0} + Quat{0, 0, 0, 1}, {1, 0, 0, 1}));
    }
    SECTION("+= matches +") {
        Quat c = a;
        c += b;
        CHECK(Equal(c, a + b));
    }
    SECTION("* by a scalar, on both sides") {
        CHECK(Equal(a * 2, {2, 4, 6, 8}));
        CHECK(Equal(2 * a, {2, 4, 6, 8}));
    }
    SECTION("*= matches *") {
        Quat c = a;
        c *= -3;
        CHECK(Equal(c, a * -3));
    }
    SECTION("/ by a scalar") {
        CHECK(Equal(Quat{2, 4, 6, 8} / 2, a));
    }
}

TEST_CASE("Quat Hamilton product", "[math][quat]") {
    // Basis units: i*j = k, j*k = i, k*i = j, i*i = -1.
    const Quat i{0, 1, 0, 0};
    const Quat j{0, 0, 1, 0};
    const Quat k{0, 0, 0, 1};

    CHECK(Equal(i * j, k));
    CHECK(Equal(j * k, i));
    CHECK(Equal(k * i, j));
    CHECK(Equal(j * i, k * -1));
    CHECK(Equal(i * i, {-1, 0, 0, 0}));
}

TEST_CASE("Quat Dot", "[math][quat]") {
    const Quat a{1, 2, 3, 4};
    const Quat b{5, -6, 7, -8};

    CHECK(Dot(a, b) == 5 - 12 + 21 - 32);
    CHECK(Dot(a, a) == a.LenSq());
    CHECK(Dot(a, b) == Dot(b, a));
}

TEST_CASE("Quat FromAxisAngle", "[math][quat]") {
    SECTION("known value: 90 degrees about Z") {
        const Real h = std::sqrt(Real(0.5));
        CheckNear(Quat::FromAxisAngle({0, 0, 1}, kPi / 2), {h, 0, 0, h});
    }
    SECTION("the axis does not need to be unit length") {
        CheckNear(Quat::FromAxisAngle({0, 0, 5}, Real(0.3)),
                  Quat::FromAxisAngle({0, 0, 1}, Real(0.3)));
    }
    SECTION("result is a unit quaternion") {
        CHECK_THAT(SampleQ().Len(), WithinAbs(1.0, 1e-15));
    }
    SECTION("angle 0 is the identity") {
        CheckNear(Quat::FromAxisAngle({1, 2, 3}, 0), Quat::Identity());
    }
    SECTION("a full turn flips the sign but is the same rotation") {
        const Quat q = Quat::FromAxisAngle({1, 2, 3}, Real(0.5));
        const Quat r = Quat::FromAxisAngle({1, 2, 3}, Real(0.5) + 2 * kPi);
        CheckNear(r, q * -1);
        CheckSameRotation(r, q);
    }
}

TEST_CASE("Quat Rotate", "[math][quat]") {
    SECTION("90 degrees about Z maps X to Y (right-handed)") {
        const Quat q = Quat::FromAxisAngle({0, 0, 1}, kPi / 2);
        CheckNear(q.Rotate({1, 0, 0}), {0, 1, 0});
        CheckNear(q.Rotate({0, 1, 0}), {-1, 0, 0});
        CheckNear(q.Rotate({0, 0, 1}), {0, 0, 1});
    }
    SECTION("90 degrees about X maps Y to Z") {
        const Quat q = Quat::FromAxisAngle({1, 0, 0}, kPi / 2);
        CheckNear(q.Rotate({0, 1, 0}), {0, 0, 1});
    }
    SECTION("vectors along the axis are unchanged") {
        const Vec3 axis{1, -2, 3};
        CheckNear(SampleQ().Rotate(axis), axis);
    }
    SECTION("preserves length") {
        const Vec3 v{4, 5, -6};
        CHECK_THAT(SampleQ().Rotate(v).Len(), WithinAbs(v.Len(), 1e-12));
    }
    SECTION("the identity leaves vectors unchanged") {
        const Vec3 v{4, 5, -6};
        CHECK(Equal(Quat::Identity().Rotate(v), v));
    }
    SECTION("composition: (a * b) rotates by b first, then a") {
        const Quat a = SampleQ();
        const Quat b = Quat::FromAxisAngle({0, 1, 1}, Real(-1.2));
        const Vec3 v{4, 5, -6};
        CheckNear((a * b).Rotate(v), a.Rotate(b.Rotate(v)));
    }
}

TEST_CASE("Quat InvRotate", "[math][quat]") {
    const Quat q = SampleQ();
    const Vec3 v{4, 5, -6};

    CheckNear(q.InvRotate(q.Rotate(v)), v);
    CheckNear(q.Rotate(q.InvRotate(v)), v);
    // Rotating by the opposite angle is the same as the inverse.
    CheckNear(q.InvRotate(v), Quat::FromAxisAngle({1, -2, 3}, Real(-0.7)).Rotate(v));
}

TEST_CASE("Quat ToMat3 agrees with Rotate", "[math][quat]") {
    const Quat q = SampleQ();
    const Mat3 R = q.ToMat3();

    SECTION("same result on arbitrary vectors") {
        const Vec3 v{4, 5, -6};
        CheckNear(R * v, q.Rotate(v));
    }
    SECTION("columns are the rotated basis vectors") {
        CheckNear(R.cols[0], q.Rotate({1, 0, 0}));
        CheckNear(R.cols[1], q.Rotate({0, 1, 0}));
        CheckNear(R.cols[2], q.Rotate({0, 0, 1}));
    }
    SECTION("is a rotation: R^T R = I, det = 1") {
        CheckNear(R.Transposed() * R, Mat3::Identity());
        CHECK_THAT(R.Det(), WithinAbs(1.0, 1e-12));
    }
    SECTION("the conjugate gives the transpose") {
        CheckNear(q.Conjugate().ToMat3(), R.Transposed());
    }
}

TEST_CASE("Quat Integrate", "[math][quat]") {
    // Constant angular velocity about world Z, 90 degrees per second.
    const Vec3 omega{0, 0, kPi / 2};
    const int steps = 1000;
    const Real dt = Real(1) / steps;

    SECTION("zero angular velocity leaves the orientation unchanged") {
        Quat q = SampleQ();
        Integrate(q, {0, 0, 0}, dt);
        CheckNear(q, SampleQ());
    }
    SECTION("stays a unit quaternion") {
        Quat q = SampleQ();
        for (int s = 0; s < steps; ++s) Integrate(q, {3, -1, 2}, dt);
        CHECK_THAT(q.Len(), WithinAbs(1.0, 1e-12));
    }
    SECTION("from the identity, 1 s gives 90 degrees about Z") {
        Quat q = Quat::Identity();
        for (int s = 0; s < steps; ++s) Integrate(q, omega, dt);
        CheckSameRotation(q, Quat::FromAxisAngle({0, 0, 1}, kPi / 2), 1e-9);
        CheckNear(q.Rotate({1, 0, 0}), {0, 1, 0}, 1e-6);
    }
    SECTION("omega is in world space: the rotation is applied on the left") {
        const Quat q0 = SampleQ();
        Quat q = q0;
        for (int s = 0; s < steps; ++s) Integrate(q, omega, dt);
        const Quat expected = Quat::FromAxisAngle({0, 0, 1}, kPi / 2) * q0;
        CheckSameRotation(q, expected, 1e-9);
    }
}

TEST_CASE("Quat NLerp", "[math][quat]") {
    Quat a = Quat::Identity();
    Quat b = Quat::FromAxisAngle({0, 0, 1}, kPi / 2);

    SECTION("alpha = 0 gives the first, alpha = 1 the second") {
        CheckNear(NLerp(a, b, 0), a);
        CheckNear(NLerp(a, b, 1), b);
    }
    SECTION("the result is a unit quaternion") {
        for (const Real t : {0.1, 0.25, 0.5, 0.9}) {
            CHECK_THAT(NLerp(a, b, t).Len(), WithinAbs(1.0, 1e-15));
        }
    }
    SECTION("halfway between two rotations about the same axis is the half angle") {
        CheckNear(NLerp(a, b, Real(0.5)), Quat::FromAxisAngle({0, 0, 1}, kPi / 4));
    }
    SECTION("takes the short path when the inputs have opposite sign") {
        // -b is the same rotation as b: the result must not change.
        Quat minusB = b * -1;
        for (const Real t : {0.0, 0.25, 0.5, 0.75, 1.0}) {
            CheckSameRotation(NLerp(a, minusB, t), NLerp(a, b, t));
        }
        // Without the sign flip, the midpoint of a and -b would rotate the long way.
        CheckSameRotation(NLerp(a, minusB, Real(0.5)), Quat::FromAxisAngle({0, 0, 1}, kPi / 4));
    }
    SECTION("does not modify its inputs") {
        const Quat aCopy = a;
        const Quat bCopy = b;
        NLerp(a, b, Real(0.3));
        CHECK(Equal(a, aCopy));
        CHECK(Equal(b, bCopy));
    }
}
