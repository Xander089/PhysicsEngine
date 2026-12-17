#pragma once

#include <string_view>

namespace phys {

struct Version {
    int major;
    int minor;
    int patch;
};

[[nodiscard]] Version version() noexcept;
[[nodiscard]] std::string_view versionString() noexcept;

} // namespace phys
