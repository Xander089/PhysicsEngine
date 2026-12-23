#include "test_helpers.hpp"

#include <cmath>

using namespace phys;
using namespace phys::test;
using Catch::Matchers::WithinAbs;

TEST_CASE("Transform default-constructs to zero position and identity rotation", "[math][transform]") {
    
    const Transform t;
    
    CHECK(Equal(t.pos, Vec3{0,0,0}));
    CHECK(Equal(t.rot, Quat::Identity()));

}


namespace {

    constexpr Real kPi = Real(3.141592653589793238462643383279502884);

    // Body at (10, 0, 0), rotated 90 degrees about Z: its local X points along world Y.
    Transform SampleT() { return Transform{{10, 0, 0}, Quat::FromAxisAngle({0, 0, 1}, kPi / 2)}; }

    // Generic position and rotation, not aligned with any axis.
    Transform GenericT() { return Transform{{3, -1, 2}, Quat::FromAxisAngle({1, -2, 3}, Real(0.7))}; }

}

TEST_CASE("Transform PointToWorld", "[math][transform]") {
    const Transform t = SampleT();

    SECTION("known value: rotate, then translate") {
        CheckNear(t.PointToWorld({1, 0, 0}), {10, 1, 0});
        CheckNear(t.PointToWorld({0, 1, 0}), {9, 0, 0});
        CheckNear(t.PointToWorld({0, 0, 1}), {10, 0, 1});
    }
    SECTION("the local origin maps to pos") {
        CHECK(Equal(GenericT().PointToWorld({0, 0, 0}), GenericT().pos));
    }
    SECTION("the default Transform leaves points unchanged") {
        const Vec3 v{4, 5, -6};
        CHECK(Equal(Transform{}.PointToWorld(v), v));
    }
    SECTION("preserves distances between points") {
        const Transform g = GenericT();
        const Vec3 a{1, 2, 3};
        const Vec3 b{-4, 0, 5};
        CHECK_THAT((g.PointToWorld(a) - g.PointToWorld(b)).Len(), WithinAbs((a - b).Len(), 1e-12));
    }
}

TEST_CASE("Transform PointToLocal", "[math][transform]") {
    const Transform t = SampleT();

    SECTION("known value: untranslate, then rotate back") {
        CheckNear(t.PointToLocal({10, 1, 0}), {1, 0, 0});
        CheckNear(t.PointToLocal({9, 0, 0}), {0, 1, 0});
    }
    SECTION("pos maps to the local origin") {
        CheckNear(GenericT().PointToLocal(GenericT().pos), {0, 0, 0});
    }
    SECTION("round trip with PointToWorld") {
        const Transform g = GenericT();
        const Vec3 v{4, 5, -6};
        CheckNear(g.PointToLocal(g.PointToWorld(v)), v);
        CheckNear(g.PointToWorld(g.PointToLocal(v)), v);
    }
}

TEST_CASE("Transform DirToWorld", "[math][transform]") {
    const Transform t = SampleT();

    SECTION("known value: rotation only, no translation") {
        CheckNear(t.DirToWorld({1, 0, 0}), {0, 1, 0});
        CheckNear(t.DirToWorld({0, 1, 0}), {-1, 0, 0});
        CheckNear(t.DirToWorld({0, 0, 1}), {0, 0, 1});
    }
    SECTION("does not depend on pos") {
        Transform moved = GenericT();
        moved.pos = {100, -50, 7};
        const Vec3 d{4, 5, -6};
        CheckNear(moved.DirToWorld(d), GenericT().DirToWorld(d));
    }
    SECTION("preserves length: unit normals stay unit") {
        const Vec3 n = Vec3{1, 1, 1}.Normalized();
        CHECK_THAT(GenericT().DirToWorld(n).Len(), WithinAbs(1.0, 1e-15));
    }
    SECTION("local axes in world are the columns of rot.ToMat3()") {
        const Transform g = GenericT();
        const Mat3 R = g.rot.ToMat3();
        CheckNear(g.DirToWorld({1, 0, 0}), R.cols[0]);
        CheckNear(g.DirToWorld({0, 1, 0}), R.cols[1]);
        CheckNear(g.DirToWorld({0, 0, 1}), R.cols[2]);
    }
    SECTION("the difference of two points transforms as a direction") {
        const Transform g = GenericT();
        const Vec3 a{1, 2, 3};
        const Vec3 b{-4, 0, 5};
        CheckNear(g.PointToWorld(a) - g.PointToWorld(b), g.DirToWorld(a - b));
    }
}

TEST_CASE("Transform DirToLocal", "[math][transform]") {
    const Transform t = SampleT();

    SECTION("known value") {
        CheckNear(t.DirToLocal({0, 1, 0}), {1, 0, 0});
        CheckNear(t.DirToLocal({-1, 0, 0}), {0, 1, 0});
    }
    SECTION("does not depend on pos") {
        Transform moved = GenericT();
        moved.pos = {100, -50, 7};
        const Vec3 d{4, 5, -6};
        CheckNear(moved.DirToLocal(d), GenericT().DirToLocal(d));
    }
    SECTION("round trip with DirToWorld") {
        const Transform g = GenericT();
        const Vec3 d{4, 5, -6};
        CheckNear(g.DirToLocal(g.DirToWorld(d)), d);
        CheckNear(g.DirToWorld(g.DirToLocal(d)), d);
    }
}

TEST_CASE("Transform is usable at compile time", "[math][transform]") {
    constexpr Transform t{{1, 2, 3}, Quat::Identity()};

    static_assert(t.PointToWorld({1, 0, 0}).x == 2);
    static_assert(t.PointToLocal({1, 2, 3}).z == 0);
    static_assert(t.DirToWorld({0, 1, 0}).y == 1);
    static_assert(t.DirToLocal({0, 0, 1}).z == 1);
}
