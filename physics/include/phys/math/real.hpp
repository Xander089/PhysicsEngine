#pragma once

#include <limits>

namespace phys
{

    using Real = double;

    inline constexpr Real kTolerance = Real(1e-12);
    inline constexpr Real kGravity = Real(9.81);
    inline constexpr Real MAX = std::numeric_limits<Real>::max();

}