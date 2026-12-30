#pragma once

#include <bit>
#include <cstdint>

/// Tests for infinity and NaN that also work under `-ffast-math`.
///
/// That flag lets the compiler assume neither value occurs, so it turns
/// std::isfinite() into `true` and std::isnan() into `false`, and may rewrite
/// `!(x > 0)` as `x <= 0`, which is false for NaN. These look at the bits.
namespace psrio::detail {

[[nodiscard]] constexpr bool is_finite(double value) noexcept {
    constexpr std::uint64_t kExponent = 0x7FF0'0000'0000'0000U;
    return (std::bit_cast<std::uint64_t>(value) & kExponent) != kExponent;
}

[[nodiscard]] constexpr bool is_finite(float value) noexcept {
    constexpr std::uint32_t kExponent = 0x7F80'0000U;
    return (std::bit_cast<std::uint32_t>(value) & kExponent) != kExponent;
}

[[nodiscard]] constexpr bool is_nan(float value) noexcept {
    constexpr std::uint32_t kInfinity = 0x7F80'0000U;
    constexpr std::uint32_t kNoSign   = 0x7FFF'FFFFU;
    return (std::bit_cast<std::uint32_t>(value) & kNoSign) > kInfinity;
}

} // namespace psrio::detail
