#include "test_helpers.hpp"

#include <cmath>

using namespace phys;
using namespace phys::test;

TEST_CASE("Mat3 factory functions", "[math][mat3]") {
    SECTION("Identity") {
        const Mat3 I = Mat3::Identity();
        CHECK(Equal(I.cols[0], {1, 0, 0}));
        CHECK(Equal(I.cols[1], {0, 1, 0}));
        CHECK(Equal(I.cols[2], {0, 0, 1}));
    }
    SECTION("Zero") {
        const Mat3 Z = Mat3::Zero();
        for (const auto& c : Z.cols) {
            CHECK(Equal(c, {0, 0, 0}));
        }
    }
    SECTION("Diagonal") {
        const Mat3 D = Mat3::Diagonal({2, 3, 4});
        CHECK(Equal(D.cols[0], {2, 0, 0}));
        CHECK(Equal(D.cols[1], {0, 3, 0}));
        CHECK(Equal(D.cols[2], {0, 0, 4}));
    }
    SECTION("FromColumns stores the arguments as columns") {
        const Mat3 M = Mat3::FromColumns({1, 2, 3}, {4, 5, 6}, {7, 8, 9});
        CHECK(Equal(M.cols[0], {1, 2, 3}));
        CHECK(Equal(M.cols[1], {4, 5, 6}));
        CHECK(Equal(M.cols[2], {7, 8, 9}));
    }
}

TEST_CASE("Mat3 * Vec3", "[math][mat3]") {
    const Mat3 M = SampleM();

    SECTION("known value (row . v for each row)") {
        CHECK(Equal(M * Vec3{1, 2, 3}, {5, 7, 14}));
    }
    SECTION("basis vectors pick out the columns") {
        CHECK(Equal(M * Vec3{1, 0, 0}, M.cols[0]));
        CHECK(Equal(M * Vec3{0, 1, 0}, M.cols[1]));
        CHECK(Equal(M * Vec3{0, 0, 1}, M.cols[2]));
    }
    SECTION("identity leaves vectors unchanged") {
        const Vec3 v{1.5, -2, 7};
        CHECK(Equal(Mat3::Identity() * v, v));
    }
}

TEST_CASE("Mat3 * Mat3", "[math][mat3]") {
    const Mat3 M = SampleM();
    const Mat3 N = SampleN();
    const Mat3 I = Mat3::Identity();

    SECTION("identity is neutral on both sides") {
        CHECK(Equal(I * M, M));
        CHECK(Equal(M * I, M));
    }
    SECTION("known value") {
        // rows of M*N: | 6 4 1 | | 1 5 9 | | 16 1 7 |
        const Mat3 expected = Mat3::FromColumns({6, 1, 16}, {4, 5, 1}, {1, 9, 7});
        CHECK(Equal(M * N, expected));
    }
    SECTION("not commutative") {
        CHECK_FALSE(Equal(M * N, N * M));
    }
    SECTION("consistent with Mat3 * Vec3: (M*N)*v == M*(N*v)") {
        const Vec3 v{1, -2, 3};
        CHECK(Equal((M * N) * v, M * (N * v)));
    }
}

TEST_CASE("Mat3 +, -, scalar operators", "[math][mat3]") {
    const Mat3 M = SampleM();
    const Mat3 N = SampleN();

    CHECK(Equal(M + N, Mat3::FromColumns({3, 1, 4}, {2, 4, 1}, {1, 3, 5})));
    CHECK(Equal(M - M, Mat3::Zero()));
    CHECK(Equal((M + N) - N, M));
    CHECK(Equal(M * 2, M + M));
    CHECK(Equal(2 * M, M * 2));
    CHECK(Equal((M * 4) / 4, M));
    CHECK(Equal(Mat3::Identity() * 3, Mat3::Diagonal({3, 3, 3})));
}

TEST_CASE("Mat3 Transposed", "[math][mat3]") {
    const Mat3 M = SampleM();
    const Mat3 N = SampleN();

    SECTION("columns become rows") {
        CHECK(Equal(M.Transposed(), Mat3::FromColumns({2, 0, 1}, {1, 3, 0}, {0, 1, 4})));
    }
    SECTION("involution") {
        CHECK(Equal(M.Transposed().Transposed(), M));
    }
    SECTION("(M*N)^T == N^T * M^T") {
        CHECK(Equal((M * N).Transposed(), N.Transposed() * M.Transposed()));
    }
    SECTION("symmetric matrices are unchanged") {
        const Mat3 D = Mat3::Diagonal({1, 2, 3});
        CHECK(Equal(D.Transposed(), D));
    }
}

TEST_CASE("Mat3 Det", "[math][mat3]") {
    const Mat3 M = SampleM();
    const Mat3 N = SampleN();

    CHECK(Mat3::Identity().Det() == 1);
    CHECK(Mat3::Zero().Det() == 0);
    CHECK(Mat3::Diagonal({2, 3, 4}).Det() == 24);
    CHECK(M.Det() == 25);
    CHECK(M.Transposed().Det() == M.Det());
    CHECK((M * N).Det() == M.Det() * N.Det());

    SECTION("swapping two columns flips the sign") {
        const Mat3 swapped = Mat3::FromColumns(M.cols[1], M.cols[0], M.cols[2]);
        CHECK(swapped.Det() == -M.Det());
    }
    SECTION("scales with the cube of a uniform scale") {
        CHECK((M * 2).Det() == 8 * M.Det());
    }
}

TEST_CASE("Mat3 Skew", "[math][mat3]") {
    const Vec3 a{1, 2, 3};
    const Vec3 b{-2, 5, 1};
    const Mat3 S = Mat3::Skew(a);

    CHECK(Equal(S * b, Cross(a, b)));
    CHECK(Equal(S * a, {0, 0, 0}));
    CHECK(Equal(S.Transposed(), S * -1));   // anti-symmetric
    CHECK(S.Det() == 0);
}

TEST_CASE("Mat3 Singular", "[math][mat3]") {
    CHECK_FALSE(Mat3::Identity().Singular());
    CHECK_FALSE(SampleM().Singular());
    CHECK(Mat3::Zero().Singular());

    SECTION("linearly dependent columns") {
        const Vec3 a{1, 2, 3};
        const Vec3 b{-2, 5, 1};
        CHECK(Mat3::FromColumns(a, b, a + b).Singular());
        CHECK(Mat3::Skew(a).Singular());
    }
    SECTION("negative determinant is not singular (reflection)") {
        CHECK_FALSE(Mat3::Diagonal({-1, 1, 1}).Singular());
    }
    SECTION("scale invariant: tiny but well-conditioned matrices are invertible") {
        // det = 1e-15, far below any absolute epsilon, yet perfectly invertible
        CHECK_FALSE(Mat3::Diagonal({1e-5, 1e-5, 1e-5}).Singular());
    }
}

TEST_CASE("Mat3 Inv", "[math][mat3]") {
    const Mat3 I = Mat3::Identity();

    SECTION("M * M^-1 == M^-1 * M == I (non-symmetric)") {
        const Mat3 M = SampleM();
        CheckNear(M * M.Inv(), I);
        CheckNear(M.Inv() * M, I);
    }
    SECTION("identity is its own inverse") {
        CHECK(Equal(I.Inv(), I));
    }
    SECTION("diagonal inverts element-wise") {
        CHECK(Equal(Mat3::Diagonal({2, 4, 8}).Inv(), Mat3::Diagonal({0.5, 0.25, 0.125})));
    }
    SECTION("involution") {
        const Mat3 M = SampleM();
        CheckNear(M.Inv().Inv(), M);
    }
    SECTION("(M*N)^-1 == N^-1 * M^-1") {
        const Mat3 M = SampleM();
        const Mat3 N = SampleN();
        CheckNear((M * N).Inv(), N.Inv() * M.Inv());
    }
    SECTION("rotation: inverse equals transpose") {
        const Real c = std::cos(0.5);
        const Real s = std::sin(0.5);
        const Mat3 R = Mat3::FromColumns({c, s, 0}, {-s, c, 0}, {0, 0, 1});  // about z
        CheckNear(R.Inv(), R.Transposed());
    }
    SECTION("reflection (negative determinant)") {
        const Mat3 F = Mat3::Diagonal({-1, 1, 1});
        CHECK(Equal(F.Inv(), F));
    }
}

TEST_CASE("Mat3 is usable at compile time", "[math][mat3]") {
    constexpr Mat3 I = Mat3::Identity();
    constexpr Mat3 D = Mat3::Diagonal({2, 4, 8});

    static_assert(I.Det() == 1);
    static_assert((D * Vec3{1, 1, 1}).z == 8);
    static_assert(D.Inv().cols[0].x == 0.5);
    static_assert(D.Transposed().cols[2].z == 8);
    static_assert(!I.Singular());
    SUCCEED("static_asserts passed at compile time");
}
