#ifndef CATB_AAC_RECOVERED_AAC_NATIVE_END_STATE_H
#define CATB_AAC_RECOVERED_AAC_NATIVE_END_STATE_H

#include <cstdint>

namespace catb::aac::recovered {

// Raw counter fields projected from the native AAC controller. Their external
// time units are not established by the captured property/append path.
struct AacNativeEndCounterState {
    std::uint32_t accumulatedNativeValue = 0;
    std::uint32_t thresholdMultiplier = 0;
    std::uint32_t nativeTailValue = 0;
    bool thresholdReached = false;
};

// Applies the observed 0x1803CEE00 end-counter update to caller-supplied raw
// fields. Arithmetic and float conversion order match the x64 machine path.
// Returns false for null state or an invalid denominator/conversion domain;
// on failure the state is unchanged. This does not map the counters to PCM
// frames, AAC priming metadata, flush count, or container trim values.
bool UpdateAacNativeEndCounter(
    AacNativeEndCounterState* state,
    std::uint32_t addedNativeValue) noexcept;

}  // namespace catb::aac::recovered

#endif
