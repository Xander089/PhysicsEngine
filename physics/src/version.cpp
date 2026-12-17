#include "phys/version.hpp"

namespace phys {

Version version() noexcept { return {0, 1, 0}; }

std::string_view versionString() noexcept { return "0.1.0"; }

} // namespace phys
