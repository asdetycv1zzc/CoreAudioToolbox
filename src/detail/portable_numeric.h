#ifndef CATB_AAC_RECOVERED_DETAIL_PORTABLE_NUMERIC_H
#define CATB_AAC_RECOVERED_DETAIL_PORTABLE_NUMERIC_H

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

inline float ReciprocalSquareRootEstimateFloat32(const float value) noexcept
{
    std::uint32_t inputBits;
    std::memcpy(&inputBits, &value, sizeof(inputBits));
    if ((inputBits & 0x80000000u) != 0 ||
        (inputBits & 0x7f800000u) == 0 ||
        (inputBits & 0x7f800000u) == 0x7f800000u)
        return ReciprocalSquareRootFloat32(value);

    const std::uint32_t midpointBits =
        (inputBits & 0xffffe000u) | 0x00001000u;
    float midpoint;
    std::memcpy(&midpoint, &midpointBits, sizeof(midpoint));
    volatile float rounded = static_cast<float>(
        1.0 / std::sqrt(static_cast<double>(midpoint)));
    const float roundedValue = rounded;
    std::uint32_t resultBits;
    std::memcpy(&resultBits, &roundedValue, sizeof(resultBits));
    resultBits = (resultBits + 0x00000400u) & 0xfffff800u;
    float result;
    std::memcpy(&result, &resultBits, sizeof(result));
    return result;
}

// Scalar model of RCPPS for normalized positive binary32 inputs in [1, 2).
// Its estimate is constant over 12 discarded input mantissa bits and is
// rounded to the 12-bit significand grid. The midpoint is evaluated in double
// and rounded directly to that grid to preserve exact half-way cases.
inline float ReciprocalEstimateNormalizedFloat32(const float value) noexcept
{
    std::uint32_t inputBits;
    std::memcpy(&inputBits, &value, sizeof(inputBits));
    if ((inputBits & 0xff800000u) != 0x3f800000u)
        return DivideFloat32(1.0f, value);

    const std::uint32_t midpointBits =
        (inputBits & 0xfffff000u) | 0x00000800u;
    float midpoint;
    std::memcpy(&midpoint, &midpointBits, sizeof(midpoint));
    const double exact = 1.0 / static_cast<double>(midpoint);
    const float nearestFloat = static_cast<float>(exact);
    std::uint32_t nearestBits;
    std::memcpy(&nearestBits, &nearestFloat, sizeof(nearestBits));
    std::uint32_t lowerBits = nearestBits & 0xfffff800u;
    float lowerFloat;
    std::memcpy(&lowerFloat, &lowerBits, sizeof(lowerFloat));
    if (static_cast<double>(lowerFloat) > exact) {
        lowerBits -= 0x00000800u;
        std::memcpy(&lowerFloat, &lowerBits, sizeof(lowerFloat));
    }
    const std::uint32_t upperBits = lowerBits + 0x00000800u;
    float upperFloat;
    std::memcpy(&upperFloat, &upperBits, sizeof(upperFloat));
    const double lowerDistance = exact - static_cast<double>(lowerFloat);
    const double upperDistance = static_cast<double>(upperFloat) - exact;
    const std::uint32_t resultBits = upperDistance < lowerDistance ||
        (upperDistance == lowerDistance &&
         (lowerBits & 0x00000800u) != 0)
        ? upperBits : lowerBits;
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
