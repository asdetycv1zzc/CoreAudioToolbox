#ifndef CATB_AAC_RECOVERED_ANALYSIS_SOURCE_PLANES_H
#define CATB_AAC_RECOVERED_ANALYSIS_SOURCE_PLANES_H

#include "analysis_input.h"

#include <cstdint>

namespace catb::aac::recovered {

// Actual 0017C0 selector-zero target 004760. Preserves the source-alignment
// prefix, sixteen-value load/store batches, four-value tail batches and scalar
// fallback. Returns -8 for a null buffer, -6 for count<=0, otherwise zero.
std::int32_t SquarePamFloatBufferSelectorZero(
    const float* source, float* destination, std::int32_t count) noexcept;

// Actual 0017E0 selector-zero target 004BF0: first^2 + second^2, with alignment
// selected from the second source, an eight-value loaded batch and scalar tail.
// The same pointer/count statuses and their order are retained.
std::int32_t SumSquaredPamFloatBuffersSelectorZero(
    const float* first, const float* second, float* destination,
    std::int32_t count) noexcept;

// Native 0017E0 dispatched through central vDSP backends 0..6. Backends 1..4
// use eight-value batches without a prefix and add second^2 + first^2. Backend 5
// uses a source-two 32-byte prefix and sixteen-value batches, without fusion.
// Backend 6 uses 004FA0's first*first + rounded(second*second) fused operation.
// Returns -15 without stores only for selectors outside the recovered table.
std::int32_t SumSquaredPamFloatBuffers(
    const float* first, const float* second, float* destination,
    std::int32_t count) noexcept;

// Original 3E2B20. sourcePointers is a native adjacent pair of float pointers.
// Unit strides use the central vDSP operation. Other strides retain the
// original four-at-a-time write order, second^2 + first^2 operand order and
// wrapped 32-bit stride products, including the distinct scalar-tail reload.
// All reached native pointer/stride ranges must be valid.
void SumStridedPamPowerPlanesSelectorZero(
    const void* sourcePointers, std::int32_t sourceStride,
    float* destination, std::int32_t destinationStride,
    std::int32_t count) noexcept;

// Actual 3E2DC0 model-source phase, after channel tools and before 403380.
// Supports 1024/128, 1..8 channels. separateOutputs is the first-channel
// +148/+150 relation captured before analysis, as in the original caller.
// Single-output planes square then scale by captured 6372A8=0x40000000;
// dual-output planes sum squares. The long plane is always updated; eight
// short planes are updated only for extra bank, markers or sequence type 2.
// Unselected short planes retain their previous contents.
void BuildAnalysisModelSourcePlanesSelectorZero(
    AnalysisInputChannel* const* channels, std::uint32_t channelCount,
    const std::uint32_t* sequenceCodes, bool separateOutputs) noexcept;

}  // namespace catb::aac::recovered

#endif
