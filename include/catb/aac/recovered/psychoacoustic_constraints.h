#ifndef CATB_AAC_RECOVERED_PSYCHOACOUSTIC_CONSTRAINTS_H
#define CATB_AAC_RECOVERED_PSYCHOACOUSTIC_CONSTRAINTS_H

#include <cstdint>

namespace catb::aac::recovered {

// The descriptor fields are intentionally supplied as separate bindings. In
// the native 0x1804056E0 object, the coefficient view begins at +0x28 while
// the range values are read at +0x30 and +0x34; this is not collapsed into a
// semantic struct here.
struct BlockCoefficientWindowBindings {
    const float* coefficientBase;
    std::int32_t firstSample;
    std::int32_t sampleCount;
};

// Original 0x1804056E0. Multiplies block[firstSample + i] by
// coefficientBase[i] for the bound window. The caller owns the storage and
// supplies the original range/aliasing contract.
void ApplyBlockCoefficientWindow(
    float* block,
    const BlockCoefficientWindowBindings& bindings) noexcept;

// Original 0x1803FFF00. The coefficient plane is selected from
// state + mode * 0x1CC + 0x790 after the native state-byte selector passes.
struct ChannelCoefficientWindowBindings {
    const std::uint8_t* state;
    std::int32_t mode;
};

void ApplyChannelCoefficientWindow(
    float* block,
    std::int32_t sampleCount,
    const ChannelCoefficientWindowBindings& bindings) noexcept;

// Original 0x1803FA4D0's descriptor-facing view. Each length is the native
// unsigned-short count read from one record at record +0x06. The source starts
// at source + cursor and advances by each length; units remain unspecified.
struct SegmentLengthBindings {
    const std::uint16_t* lengths;
    std::int32_t segmentCount;
};

// Writes one sum of squares per segment and returns the final signed cursor.
// *cursor is both the input cursor and the native write-back cursor.
std::int32_t AccumulateSegmentSquares(
    const float* source,
    const SegmentLengthBindings& bindings,
    std::int32_t* cursor,
    float* segmentSums) noexcept;

struct BlockConstraintRowBindings {
    BlockCoefficientWindowBindings blockCoefficients;
    ChannelCoefficientWindowBindings channelCoefficients;
    std::int32_t channelSampleCount;
    SegmentLengthBindings segments;
    float scale;
    float maxGate;
};

// Binding for the unrecovered 0x1800022A0 invocation: (values, count, gate, 0).
// Its implementation remains external and must be supplied by the caller.
using UnitStrideAliasedPostProcessor = void (*)(float*, std::int32_t, float, std::int32_t);

// Composes block coefficient multiply, optional channel coefficient multiply,
// descriptor-driven square sums from cursor zero, and scalar scaling. The native
// FA7D0 unit-stride alias branch is delegated to the required opaque binding;
// postProcessor must be non-null. There is no generic-max fallback or assumed
// value units.
std::int32_t BuildBlockConstraintRow(
    float* block,
    const BlockConstraintRowBindings& bindings,
    float* segmentSums,
    float* rowValues,
    UnitStrideAliasedPostProcessor postProcessor) noexcept;

// The scalar strided multiply used by the FA9F0 post-processing boundary.
void ScaleStridedValues(
    const float* source,
    std::int32_t sourceStride,
    float scale,
    float* destination,
    std::int32_t destinationStride,
    std::int32_t count) noexcept;

// Element-wise max gate corresponding to the observable compare/store body of
// 0x1803FA7D0. The opaque alias-specialized helper used by the native caller
// is deliberately not assigned additional semantics here.
void ApplyMaxGate(
    const float* source,
    std::int32_t sourceStride,
    const float* gateValue,
    float* destination,
    std::int32_t destinationStride,
    std::int32_t count) noexcept;

}  // namespace catb::aac::recovered

#endif
