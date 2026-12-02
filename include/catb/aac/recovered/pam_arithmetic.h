#ifndef CATB_AAC_RECOVERED_PAM_ARITHMETIC_H
#define CATB_AAC_RECOVERED_PAM_ARITHMETIC_H

#include <cstdint>

namespace catb::aac::recovered {

// These entry points explicitly select the observed selector-zero kernels.
// Each returns -8 for a null required buffer, -6 for a nonpositive count,
// and 0 on success, with buffer validation taking precedence over count.

// Original 001800 -> 005170 -> 01F900. Fills DWORDs with the value's bits.
std::int32_t FillPamWordsSelectorZero(
    std::int32_t value, std::int32_t* destination,
    std::int32_t count) noexcept;

// Original 002230 -> 0122F0. Ordered zero uses the native forward-copy path.
std::int32_t AddPamFloatConstantSelectorZero(
    const float* source, float value, float* destination,
    std::int32_t count) noexcept;

// Original 002300 -> 01D6C0. Adds first + second with the native scalar/SIMD
// access batches. No non-overlap precondition is added.
std::int32_t AddPamFloatBuffersSelectorZero(
    const float* first, const float* second, float* destination,
    std::int32_t count) noexcept;

// Original 002320 -> 01DB80. Subtracts second - first, including for an
// in-place second/destination; retains native scalar/SIMD access batches.
std::int32_t SubtractPamFloatBuffersSelectorZero(
    const float* first, const float* second, float* destination,
    std::int32_t count) noexcept;

// Central native dispatch for 002300/002320. Backends 0 and 6 are recovered;
// backend 6 follows the 1D9E0/1DEA0 AVX lane batches. Other selectors return -15.
std::int32_t AddPamFloatBuffersNative(
    const float* first, const float* second, float* destination,
    std::int32_t count, std::int32_t backendSelector) noexcept;
std::int32_t SubtractPamFloatBuffersNative(
    const float* first, const float* second, float* destination,
    std::int32_t count, std::int32_t backendSelector) noexcept;

// Original 002460 -> 01FE10, limited to mode=0 and shift=0. Clamps to the
// captured float bounds, truncates using CVTTSS2SI/CVTTPS2DQ, and maps values
// above the upper bound to INT_MAX. Other modes/shifts are outside this API.
std::int32_t ConvertPamFloatsToIntegersSelectorZero(
    const float* source, std::int32_t* destination,
    std::int32_t count) noexcept;

// Original 002480 -> 020720, limited to shift=0. Saturates the signed sum to
// INT_MIN/INT_MAX. A zero constant uses the native forward-copy path.
std::int32_t AddPamIntegerConstantSelectorZero(
    const std::int32_t* source, std::int32_t value,
    std::int32_t* destination, std::int32_t count) noexcept;

// Original 0022A0 -> 01C4CC. Mode 0 applies MAXSS(gate, input); mode 4 applies
// MINSS(gate, input). The original input remains the second operand, preserving
// its NaN and signed-zero selection. Other modes return -5 after buffer/count
// validation. The values are processed and replaced in ascending order.
std::int32_t ApplyPamFloatGateSelectorZero(
    float* values, std::int32_t count, float gate,
    std::int32_t mode) noexcept;

}  // namespace catb::aac::recovered

#endif
