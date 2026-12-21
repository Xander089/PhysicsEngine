#include <catch2/catch_test_macros.hpp>

#include "phys/version.hpp"
#include "phys/math/vec3.hpp"
#include "phys/math/mat3.hpp"

TEST_CASE("Library reports its version", "[version]") {
    const auto v = phys::version();
    CHECK(v.major == 0);
    CHECK(v.minor == 1);
    CHECK(v.patch == 0);
    CHECK(phys::versionString() == "0.1.0");
}

TEST_CASE("Vec3 constructs correctly", "[version]") {
    const auto v = phys::Vec3{0,0,0};
    CHECK(v.x == 0);
    CHECK(v.y == 0);
    CHECK(v.z == 0);
}
