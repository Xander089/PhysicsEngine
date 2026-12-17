#include <catch2/catch_test_macros.hpp>

#include "phys/version.hpp"

TEST_CASE("Library reports its version", "[version]") {
    const auto v = phys::version();
    CHECK(v.major == 0);
    CHECK(v.minor == 1);
    CHECK(v.patch == 0);
    CHECK(phys::versionString() == "0.1.0");
}
