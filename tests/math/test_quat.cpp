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
