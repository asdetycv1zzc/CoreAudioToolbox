#include "pam_kernels.h"
#include "detail/portable_numeric.h"

#include <cstdint>
// #include <xmmintrin.h>  // Retained CPU-specific dependency.

namespace {

static_assert(sizeof(int) == 4, "recovered PAM class arithmetic requires 32-bit int");

std::int32_t signedFromBits(std::uint32_t bits)
{
    const std::int64_t value = static_cast<std::int64_t>(bits);
    return static_cast<std::int32_t>(bits <= 0x7FFFFFFFu ? value : value - 0x100000000LL);
}

std::int32_t add32(std::int32_t first, std::int32_t second)
{
    return signedFromBits(static_cast<std::uint32_t>(first) + static_cast<std::uint32_t>(second));
}

std::int32_t subtract32(std::int32_t first, std::int32_t second)
{
    return signedFromBits(static_cast<std::uint32_t>(first) - static_cast<std::uint32_t>(second));
}

float convertInt32ToFloat(std::int32_t value)
{
    return static_cast<float>(value);
}

float multiplyScalar(float first, float second)
{
    return catb::aac::recovered::detail::MultiplyFloat32(first, second);
}

float addScalar(float first, float second)
{
    return catb::aac::recovered::detail::AddFloat32(first, second);
}

}  // namespace

namespace catb::aac::recovered {

void ComputePamScaleAndClass(
    int bitRate,
    int lowerClass,
    int upperClass,
    int requestedClass,
    float* scaleOut,
    int* classOut,
    const PamScaleClassTableBindings& tables)
{
    int rateClass = 0;
    if (bitRate > 6000) {
        for (int index = 1; index <= 29; ++index) {
            ++rateClass;
            if (tables.bitRateThresholds[index] >= bitRate)
                break;
        }

        if (rateClass > 0) {
            const float rateValue = convertInt32ToFloat(bitRate);
            const std::int32_t adjacentSum = add32(
                tables.bitRateThresholds[rateClass - 1],
                tables.bitRateThresholds[rateClass]);
            const float midpoint = multiplyScalar(
                convertInt32ToFloat(adjacentSum), tables.midpointMultiplier);
            if (midpoint > rateValue)
                --rateClass;
        }
    }

    int selectedClass = requestedClass;
    float adjustment;
    if (requestedClass < lowerClass) {
        selectedClass = lowerClass;
        adjustment = multiplyScalar(
            convertInt32ToFloat(subtract32(lowerClass, requestedClass)),
            tables.lowerClassAdjustmentMultiplier);
    } else if (requestedClass > upperClass) {
        selectedClass = upperClass;
        adjustment = convertInt32ToFloat(subtract32(requestedClass, upperClass));
    } else {
        adjustment = 0.0f;
    }

    const std::int32_t combinedClass = add32(selectedClass, rateClass);
    const float scaledClass = multiplyScalar(
        convertInt32ToFloat(requestedClass), tables.requestedClassMultiplier);
    *scaleOut = addScalar(scaledClass, adjustment);
    *classOut = combinedClass;
}

}  // namespace catb::aac::recovered
