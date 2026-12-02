#ifndef CATB_AAC_RECOVERED_ANALYSIS_WINDOW_H
#define CATB_AAC_RECOVERED_ANALYSIS_WINDOW_H

#include "sample_arithmetic.h"

#include <cstddef>
#include <cstdint>

namespace catb::aac::recovered {

struct AnalysisNumericalBindings;

struct AnalysisWindowCoefficients {
    float* segment;
    float* full;
};

struct AnalysisPlanHolder;

// Fields consumed/produced by 4B17C0 and 4B1860. The initial eight bytes
// retain their observed storage without assigning a role.
struct AnalysisComplexState {
    std::uint8_t reserved_00[8];
    std::uint32_t exponentWord;
    std::uint32_t complexLength;
    AnalysisPlanHolder* holder;
};

// A 0x30-byte descriptor, distinct from the central complex-transform plan.
struct AnalysisTransformDescriptor {
    std::uint32_t sampleCount;
    std::uint32_t reserved_04;
    AnalysisComplexState complexState;
    const float* coefficients;
    std::uint32_t normalizationBits;
    std::uint32_t reserved_2c;
};

static_assert(sizeof(AnalysisComplexState) == 0x18);
static_assert(offsetof(AnalysisComplexState, exponentWord) == 8);
static_assert(offsetof(AnalysisComplexState, complexLength) == 0x0C);
static_assert(offsetof(AnalysisComplexState, holder) == 0x10);
static_assert(sizeof(AnalysisTransformDescriptor) == 0x30);
static_assert(offsetof(AnalysisTransformDescriptor, complexState) == 8);
static_assert(offsetof(AnalysisTransformDescriptor, coefficients) == 0x20);
static_assert(offsetof(AnalysisTransformDescriptor, normalizationBits) == 0x28);

struct AnalysisWindowState {
    void* reserved_00;
    AnalysisWindowCoefficients shapes[2];
    float* history;
    std::uint64_t historyElements;
    std::uint8_t* previousShape;
    std::uint64_t channelCount;
    AnalysisTransformDescriptor fullTransform;
    AnalysisTransformDescriptor segmentTransform;
};

struct AnalysisWindowBindings {
    // Original all-unit-stride multiplication boundary of 0x1803FFC80.
    UnitStrideMultiply unitStrideMultiply;
    // Original 0x1800017A0. Its implementation is kept explicit; no padding
    // algorithm is inferred from the callers of this helper.
    void (*processRegion)(float* samples, int count);
};

using AnalysisBufferTransform = std::uint64_t (*)(
    AnalysisTransformDescriptor* descriptor, float* first, float* second);

// Original 0x180445F00: exchange 32-bit sample representations, in order.
// Nonpositive counts do nothing. Signed strides are measured in samples.
void SwapStridedSampleBits(
    float* first, int firstStride, float* second, int secondStride, int count);

// Original 0x1804455D0. Sequence codes 0..3 and shape indices 0..1 are the
// observed internal values. The function updates the channel's history and
// previousShape, and prepares two float buffers for the numerical transform.
// All reached bindings and every computed sample address must be valid.
// The fixed temporary storage is 4608 bytes, as in the original function;
// callers must supply compatible lengths (the original adds no size guard).
std::uint32_t PrepareAnalysisWindows(
    AnalysisWindowState* state, std::uint32_t channelIndex,
    std::uint32_t sequenceCode, std::uint32_t currentShape,
    float* first, float* second, const AnalysisWindowBindings& bindings);

// Original 0x180445A00 / 0x180445AA0. Sequence 2 executes eight segment
// transforms; other sequences execute one full transform. The numerical
// callbacks are different original boundaries: 0x18046AE80 and 0x18046B040.
// Their return values are ignored, retaining the preparation status.
std::uint32_t AnalyzeWindowedDualBuffers(
    AnalysisWindowState* state, std::uint32_t channelIndex,
    std::uint32_t currentShape, std::uint32_t sequenceCode,
    float* first, float* second, const AnalysisWindowBindings& bindings,
    AnalysisBufferTransform transform);

std::uint32_t AnalyzeWindowedSingleBuffer(
    AnalysisWindowState* state, std::uint32_t channelIndex,
    std::uint32_t currentShape, std::uint32_t sequenceCode,
    float* samples, const AnalysisWindowBindings& bindings,
    AnalysisBufferTransform transform);

// Direct production numerical path, retaining the same preparation status and
// one/eight block traversal. The generic pre/mid/post operations are supplied by
// analysis_transform; central backend dispatch remains an explicit binding.
std::uint32_t AnalyzeWindowedDualBuffers(
    AnalysisWindowState* state, std::uint32_t channelIndex,
    std::uint32_t currentShape, std::uint32_t sequenceCode,
    float* first, float* second, const AnalysisWindowBindings& bindings,
    const AnalysisNumericalBindings& numerical);
std::uint32_t AnalyzeWindowedSingleBuffer(
    AnalysisWindowState* state, std::uint32_t channelIndex,
    std::uint32_t currentShape, std::uint32_t sequenceCode,
    float* samples, const AnalysisWindowBindings& bindings,
    const AnalysisNumericalBindings& numerical);

}  // namespace catb::aac::recovered

#endif
