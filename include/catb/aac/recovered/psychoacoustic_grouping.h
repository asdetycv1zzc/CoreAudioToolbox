#ifndef CATB_AAC_RECOVERED_PSYCHOACOUSTIC_GROUPING_H
#define CATB_AAC_RECOVERED_PSYCHOACOUSTIC_GROUPING_H

#include <cstdint>

namespace catb::aac::recovered {

// Actual low-float result of 605D90, fixed to its runtime-zero SSE path.
// Preconditions: input is positive and finite. Normal and subnormal inputs,
// the near-one polynomial and the mask-derived lookup domain are supported.
// The current SSE control/rounding state is retained; subnormal inputs require
// the native positive-input comparison to recognize them (DAZ disabled).
// Nonpositive/nonfinite error handling and the AVX/FMA runtime are outside
// this binding. The name does not assign an unproven logarithm base.
float EvaluatePamPositiveFloatLogSelectorZero(float input) noexcept;

// Original 3FE4E0, called after PublishPsychoacousticModelOutputs for type 2.
// nativeChannel+0x248 must point at its writable 0x8c decision state. Repeat
// DWORDs start at decision+0x44; the group count is at decision+0x64. Other
// decision bytes and repeat slots beyond the written count are retained.
//
// bandCount<6 preserves the original three groups [2,2,3] and does not read
// modelBlock. Otherwise bandCount must be 6..15, with eight 15-float rows at
// modelBlock+0x7ec. Every reached row value plus the original 100.0f bias must
// be positive and finite. The two sequential log sums are scaled by the
// original 10.0f/(half-2) and 10.0f/(bandCount-half), respectively.
void UpdatePsychoacousticShortWindowGroups(
    void* nativeChannel, const void* modelBlock, std::int32_t bandCount) noexcept;

}  // namespace catb::aac::recovered

#endif
