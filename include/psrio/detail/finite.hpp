#pragma once

#include <bit>
#include <cstdint>
#include <optional>
#include <type_traits>

/// Tests for infinity and NaN that also work under `-ffast-math`.
///
/// That flag lets the compiler assume neither value occurs, so it turns
/// std::isfinite() into `true` and std::isnan() into `false`, and may rewrite
/// `!(x > 0)` as `x <= 0`, which is false for NaN. These look at the bits.
///
/// They take references because Clang also assumes that a floating-point
/// argument passed by value is finite.
namespace psrio::detail {

/// The bits of @p value. Under `-ffast-math` they pass through a volatile:
/// otherwise Clang sees that they came from a floating-point value and folds
/// the tests below to a constant.
template <typename Bits, typename Real>
[[nodiscard]] constexpr Bits float_bits(const Real& value) noexcept {
#if defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__
    constexpr bool kFiniteMath = true;
#else
    constexpr bool kFiniteMath = false;
#endif
    if (kFiniteMath && !std::is_constant_evaluated()) {
        const volatile Bits bits = std::bit_cast<Bits>(value);
        return bits;
    }
    return std::bit_cast<Bits>(value);
}

[[nodiscard]] constexpr bool is_finite(const double& value) noexcept {
    constexpr std::uint64_t kExponent = 0x7FF0'0000'0000'0000U;
    return (float_bits<std::uint64_t>(value) & kExponent) != kExponent;
}

[[nodiscard]] constexpr bool is_finite(const float& value) noexcept {
    constexpr std::uint32_t kExponent = 0x7F80'0000U;
    return (float_bits<std::uint32_t>(value) & kExponent) != kExponent;
}

[[nodiscard]] constexpr bool is_nan(const float& value) noexcept {
    constexpr std::uint32_t kInfinity = 0x7F80'0000U;
    constexpr std::uint32_t kNoSign   = 0x7FFF'FFFFU;
    return (float_bits<std::uint32_t>(value) & kNoSign) > kInfinity;
}

/// @p value, or nothing if it is missing, infinite, or NaN. Files use those for
/// a pointing or period that is not known.
[[nodiscard]] constexpr std::optional<double>
known(std::optional<double> value) noexcept {
    return value.has_value() && is_finite(*value) ? value : std::nullopt;
}

} // namespace psrio::detail
