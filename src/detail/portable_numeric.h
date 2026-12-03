#ifndef CATB_AAC_RECOVERED_DETAIL_PORTABLE_NUMERIC_H
#define CATB_AAC_RECOVERED_DETAIL_PORTABLE_NUMERIC_H

#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>

namespace catb::aac::recovered::detail {

// Ordinary scalar C++ operations used instead of explicit x86 SIMD/assembly.
// Volatile temporaries preserve a distinct IEEE-754 rounding point and stop
// an optimizing compiler from contracting these operations into an FMA.
inline float AddFloat32(const float lhs, const float rhs) noexcept
{
    volatile float result = lhs + rhs;
    return result;
}

inline float SubtractFloat32(const float lhs, const float rhs) noexcept
{
    volatile float result = lhs - rhs;
    return result;
}

inline float MultiplyFloat32(const float lhs, const float rhs) noexcept
{
    volatile float result = lhs * rhs;
    return result;
}

inline float DivideFloat32(const float lhs, const float rhs) noexcept
{
    volatile float result = lhs / rhs;
    return result;
}

inline double AddFloat64(const double lhs, const double rhs) noexcept
{
    volatile double result = lhs + rhs;
    return result;
}

inline double SubtractFloat64(const double lhs, const double rhs) noexcept
{
    volatile double result = lhs - rhs;
    return result;
}

inline double MultiplyFloat64(const double lhs, const double rhs) noexcept
{
    volatile double result = lhs * rhs;
    return result;
}

inline double DivideFloat64(const double lhs, const double rhs) noexcept
{
    volatile double result = lhs / rhs;
    return result;
}

inline float SquareRootFloat32(const float value) noexcept
{
    return std::sqrt(value);
}

inline double SquareRootFloat64(const double value) noexcept
{
    return std::sqrt(value);
}

inline std::int32_t TruncateFloatToInt32(const float value) noexcept
{
    if (!std::isfinite(value) || value < -2147483648.0f ||
        value >= 2147483648.0f)
        return std::numeric_limits<std::int32_t>::min();
    return static_cast<std::int32_t>(value);
}

inline std::int64_t TruncateFloatToInt64(const float value) noexcept
{
    if (!std::isfinite(value) || value < -9223372036854775808.0f ||
        value >= 9223372036854775808.0f)
        return std::numeric_limits<std::int64_t>::min();
    return static_cast<std::int64_t>(value);
}

inline std::int32_t TruncateDoubleToInt32(const double value) noexcept
{
    if (!std::isfinite(value) || value < -2147483648.0 ||
        value >= 2147483648.0)
        return std::numeric_limits<std::int32_t>::min();
    return static_cast<std::int32_t>(value);
}

// MAXSS/MINSS select the second source for equal values, signed-zero ties,
// and unordered comparisons. Keep that operand rule without SIMD intrinsics.
inline float MaxFloat32SecondOnTie(const float first, const float second) noexcept
{
    return first > second ? first : second;
}

inline float MinFloat32SecondOnTie(const float first, const float second) noexcept
{
    return first < second ? first : second;
}

inline double MaxFloat64SecondOnTie(const double first, const double second) noexcept
{
    return first > second ? first : second;
}

inline double MinFloat64SecondOnTie(const double first, const double second) noexcept
{
    return first < second ? first : second;
}

inline float ReciprocalSquareRootFloat32(const float value) noexcept
{
    return DivideFloat32(1.0f, SquareRootFloat32(value));
}

constexpr std::uint32_t ReciprocalRootMidpointBits(
    const std::uint32_t parity, const std::uint32_t bucket) noexcept
{
    const std::uint64_t denominator = 2048u >> parity;
    const std::uint64_t numerator = 2049u + 2u * bucket;
    const std::uint64_t square = (std::uint64_t{1} << 48) * denominator;
    const std::uint64_t quotient = square / numerator;
    std::uint64_t lower = 0;
    std::uint64_t upper = std::uint64_t{1} << 24;
    while (lower + 1 < upper) {
        const std::uint64_t middle = (lower + upper) / 2;
        if (middle * middle <= quotient)
            lower = middle;
        else
            upper = middle;
    }
    // Round the binary32 significand before rounding to the estimate's grid.
    const std::uint64_t midpoint = 2 * lower + 1;
    const std::uint64_t boundary = numerator * midpoint * midpoint;
    if (4 * square > boundary || (4 * square == boundary && (lower & 1u) != 0))
        ++lower;
    const std::uint32_t bits = 0x3f000000u +
        static_cast<std::uint32_t>(lower - (1u << 23));
    return (bits + 0x400u) & 0xfffff800u;
}

inline float ReciprocalSquareRootEstimateFloat32(const float value) noexcept
{
    std::uint32_t inputBits;
    std::memcpy(&inputBits, &value, sizeof(inputBits));
    if ((inputBits & 0x80000000u) != 0 ||
        (inputBits & 0x7f800000u) == 0 ||
        (inputBits & 0x7f800000u) == 0x7f800000u)
        return ReciprocalSquareRootFloat32(value);

    static constexpr auto midpoints = [] {
        std::array<std::uint32_t, 2048> result{};
        for (std::uint32_t parity = 0; parity < 2; ++parity)
            for (std::uint32_t bucket = 0; bucket < 1024; ++bucket)
                result[parity * 1024 + bucket] = ReciprocalRootMidpointBits(parity, bucket);
        return result;
    }();
    const std::uint32_t exponent = (inputBits >> 23) & 0xffu;
    const std::uint32_t normalizedExponent = 128u - (exponent & 1u);
    const std::int32_t adjustment = (static_cast<std::int32_t>(normalizedExponent) -
        static_cast<std::int32_t>(exponent)) / 2;
    const std::uint32_t index = (normalizedExponent - 127u) * 1024u +
        ((inputBits >> 13) & 0x3ffu);
    const std::uint32_t resultBits = midpoints[index] +
        static_cast<std::uint32_t>(adjustment) * 0x800000u;
    float result;
    std::memcpy(&result, &resultBits, sizeof(result));
    return result;
}

// Scalar model of RCPPS for normalized positive binary32 inputs in [1, 2).
// Its estimate is constant over 12 discarded input mantissa bits and is
// rounded to the 12-bit significand grid. Midpoint reciprocals are generated
// at compile time using integer division, without floating-point rounding.
inline float ReciprocalEstimateNormalizedFloat32(const float value) noexcept
{
    std::uint32_t inputBits;
    std::memcpy(&inputBits, &value, sizeof(inputBits));
    if ((inputBits & 0xff800000u) != 0x3f800000u)
        return DivideFloat32(1.0f, value);

    static constexpr auto midpoints = [] {
        std::array<std::uint32_t, 2048> result{};
        for (std::uint32_t bucket = 0; bucket < result.size(); ++bucket) {
            const std::uint32_t divisor = 4097u + 2u * bucket;
            // Odd divisors exclude half-grid ties in 8192 / midpoint.
            const std::uint32_t rounded = (0x02000000u + divisor / 2u) / divisor;
            result[bucket] = 0x3f000000u | ((rounded - 4096u) << 11);
        }
        return result;
    }();
    const std::uint32_t resultBits = midpoints[(inputBits >> 12) & 0x7ffu];
    float result;
    std::memcpy(&result, &resultBits, sizeof(result));
    return result;
}

inline float ReciprocalEstimateFloat32(const float value) noexcept
{
    std::uint32_t inputBits;
    std::memcpy(&inputBits, &value, sizeof(inputBits));
    const std::uint32_t exponent = (inputBits >> 23) & 0xffu;
    if ((inputBits & 0x80000000u) != 0 || exponent == 0 || exponent == 0xffu)
        return DivideFloat32(1.0f, value);

    const std::uint32_t normalizedBits =
        (inputBits & 0x007fffffu) | 0x3f800000u;
    float normalized;
    std::memcpy(&normalized, &normalizedBits, sizeof(normalized));
    const float estimate = ReciprocalEstimateNormalizedFloat32(normalized);
    std::uint32_t estimateBits;
    std::memcpy(&estimateBits, &estimate, sizeof(estimateBits));
    const std::int32_t adjustedExponent = static_cast<std::int32_t>(
        (estimateBits >> 23) & 0xffu) + 127 - static_cast<std::int32_t>(exponent);
    if (adjustedExponent <= 0 || adjustedExponent >= 0xff)
        return DivideFloat32(1.0f, value);
    const std::uint32_t resultBits = (estimateBits & 0x807fffffu) |
        (static_cast<std::uint32_t>(adjustedExponent) << 23);
    float result;
    std::memcpy(&result, &resultBits, sizeof(result));
    return result;
}

}  // namespace catb::aac::recovered::detail

#endif
