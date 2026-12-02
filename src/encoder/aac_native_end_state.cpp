#include "aac_native_end_state.h"

#include <cmath>
#include <cstring>
#include <limits>

namespace catb::aac::recovered {
namespace {

std::int32_t signedBits(const std::uint32_t value) noexcept
{
    std::int32_t result;
    static_assert(sizeof(result) == sizeof(value));
    std::memcpy(&result, &value, sizeof(result));
    return result;
}

}  // namespace

bool UpdateAacNativeEndCounter(
    AacNativeEndCounterState* const state,
    const std::uint32_t addedNativeValue) noexcept
{
    if (state == nullptr)
        return false;

    AacNativeEndCounterState next = *state;
    next.accumulatedNativeValue += addedNativeValue;
    const std::uint32_t threshold =
        next.thresholdMultiplier * next.nativeTailValue;
    if (threshold <= next.accumulatedNativeValue) {
        const std::int32_t signedTotal =
            signedBits(next.accumulatedNativeValue);
        const std::int32_t signedMultiplier =
            signedBits(next.thresholdMultiplier);
        const std::int32_t signedTail = signedBits(next.nativeTailValue);
        if (signedTotal < 0 || signedMultiplier <= 0 || signedTail < 0)
            return false;

        const float totalAsFloat = static_cast<float>(signedTotal);
        const float multiplierAsFloat = static_cast<float>(signedMultiplier);
        const float tailAsFloat = static_cast<float>(signedTail);
        const float perUnit = totalAsFloat / multiplierAsFloat;
        const float remaining = perUnit - tailAsFloat;
        const double rounded = static_cast<double>(remaining) + 0.5;
        if (!std::isfinite(rounded) ||
            rounded < static_cast<double>(std::numeric_limits<std::int64_t>::min()) ||
            rounded >= static_cast<double>(std::numeric_limits<std::int64_t>::max()))
            return false;

        const auto adjustment = static_cast<std::int64_t>(rounded);
        next.nativeTailValue += static_cast<std::uint32_t>(adjustment);
        next.thresholdReached = true;
    }

    *state = next;
    return true;
}

}  // namespace catb::aac::recovered
