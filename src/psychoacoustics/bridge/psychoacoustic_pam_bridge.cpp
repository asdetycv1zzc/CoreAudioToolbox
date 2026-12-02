#include "psychoacoustic_pam_bridge.h"

#include "analysis_primitives.h"
#include "pam_arithmetic.h"
#include "pam_indexed_scaling.h"
#include "psychoacoustic_constraints.h"
#include "sample_arithmetic.h"
#include "detail/portable_numeric.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
// #include <xmmintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(void*) == 8);
static_assert(sizeof(float) == 4);
static_assert(sizeof(std::int32_t) == 4);
static_assert(sizeof(std::uint16_t) == 2);

std::int32_t signedBits(const std::uint32_t bits) noexcept
{
    return bits <= 0x7fffffffu
        ? static_cast<std::int32_t>(bits)
        : -1 - static_cast<std::int32_t>(~bits);
}

std::int32_t subtractWrapped(const std::int32_t left,
                             const std::int32_t right) noexcept
{
    return signedBits(static_cast<std::uint32_t>(left) -
                      static_cast<std::uint32_t>(right));
}

std::int32_t addWrapped(const std::int32_t left,
                        const std::uint32_t right) noexcept
{
    return signedBits(static_cast<std::uint32_t>(left) + right);
}

template <typename T>
T loadField(const void* const base, const std::size_t offset) noexcept
{
    T value;
    std::memcpy(&value,
                static_cast<const unsigned char*>(base) + offset,
                sizeof(value));
    return value;
}

#if 0  // Retained original scalar SSE wrappers and reduction.
__m128 multiplyScalar(const __m128 left, const __m128 right) noexcept
{ return _mm_mul_ss(left, right); }
__m128 addScalar(const __m128 left, const __m128 right) noexcept
{ return _mm_add_ss(left, right); }
float addSquare(const float sum, const float sample) noexcept
{
    const __m128 product = multiplyScalar(_mm_set_ss(sample), _mm_set_ss(sample));
    return _mm_cvtss_f32(addScalar(_mm_set_ss(sum), product));
}
#endif

float addSquare(const float sum, const float sample) noexcept
{
    return detail::AddFloat32(
        sum, detail::MultiplyFloat32(sample, sample));
}

void prepareAnalysisWindow(float* const samples,
                           const void* const plan,
                           const std::int32_t sampleCount) noexcept
{
    const std::int32_t windowEnd = loadField<std::int32_t>(plan, 0x0c);
    const std::int32_t coefficientCount = loadField<std::int32_t>(plan, 0x18);
    const float* const coefficientSource =
        loadField<const float*>(plan, 0x20);

    // Original 0x180418000 weights [windowEnd-count, windowEnd) in place.
    if (coefficientCount > 0) {
        const std::int32_t multiplyStart =
            subtractWrapped(windowEnd, coefficientCount);
        float* const multiplyDestination = samples + multiplyStart;
        const AnalysisWindowBindings& primitives =
            NativeAnalysisWindowBindings();
        MultiplyStridedElements(
            multiplyDestination, 1,
            const_cast<float*>(coefficientSource), 1,
            multiplyDestination, 1,
            coefficientCount,
            primitives.unitStrideMultiply);
    }

    if (windowEnd < sampleCount) {
        const std::int32_t clearCount = subtractWrapped(sampleCount, windowEnd);
        BackendZeroAnalysisWindowBindings().processRegion(
            samples + windowEnd, clearCount);
    }
}

void accumulateFourLaneSegments(const float* const samples,
                                const std::uint16_t* const segmentLengths,
                                const std::uint32_t segmentCount,
                                float* const segmentSquares) noexcept
{
    std::int32_t cursor = 0;
    for (std::uint32_t segment = 0; segment < segmentCount; ++segment) {
        const std::uint32_t length = segmentLengths[segment];
        const std::uint32_t eightSampleEnd = length & 0xfffffff8u;
        // Native FA700 drops any 1-3 sample remainder and advances by this end.
        const std::uint32_t fourSampleEnd = length & 0xfffffffcu;
        float sum0 = 0.0f;
        float sum1 = 0.0f;
        float sum2 = 0.0f;
        float sum3 = 0.0f;
        std::uint32_t index = 0;

        for (; index < eightSampleEnd; index += 8) {
            const float* const batch = samples +
                static_cast<std::ptrdiff_t>(cursor) + index;
            sum0 = addSquare(addSquare(sum0, batch[0]), batch[4]);
            sum1 = addSquare(addSquare(sum1, batch[1]), batch[5]);
            sum2 = addSquare(addSquare(sum2, batch[2]), batch[6]);
            sum3 = addSquare(addSquare(sum3, batch[3]), batch[7]);
        }

        for (; index < fourSampleEnd; index += 4) {
            const float* const batch = samples +
                static_cast<std::ptrdiff_t>(cursor) + index;
            sum0 = addSquare(sum0, batch[0]);
            sum1 = addSquare(sum1, batch[1]);
            sum2 = addSquare(sum2, batch[2]);
            sum3 = addSquare(sum3, batch[3]);
        }

        // FA7AD..FA7C2 reduces two pairs; retain the exact association.
        const float sum03 = detail::AddFloat32(sum0, sum3);
        const float sum21 = detail::AddFloat32(sum2, sum1);
        segmentSquares[segment] = detail::AddFloat32(sum03, sum21);
        cursor = addWrapped(cursor, fourSampleEnd);
    }
}

void accumulateSegments(const float* const samples,
                        const std::uint16_t* const descriptor,
                        const std::uint32_t segmentCount,
                        float* const segmentSquares,
                        const PamSegmentSumKernel kernel) noexcept
{
    const std::uint16_t* const lengths = descriptor + 3;
    if (kernel == PamSegmentSumKernel::scalar) {
        std::int32_t cursor = 0;
        const SegmentLengthBindings bindings{
            lengths, static_cast<std::int32_t>(segmentCount)};
        (void)AccumulateSegmentSquares(samples, bindings, &cursor, segmentSquares);
        return;
    }

    accumulateFourLaneSegments(samples, lengths, segmentCount, segmentSquares);
}

void scaleAndGate(const float* const blockValues,
                  float* const denominatorValues,
                  const std::uint32_t segmentCount,
                  const PamSidePayloadScales& scales) noexcept
{
    const std::int32_t count = static_cast<std::int32_t>(segmentCount);
    (void)ScalePamFloatBufferSelectorZero(
        blockValues, scales.blockScale, denominatorValues, count);
    (void)ApplyPamFloatGateSelectorZero(
        denominatorValues, count, scales.gate, 0);
}

}  // namespace

void PreparePamSidePayloadSelectorZero(
    float* const workSamples,
    float* const blockValues,
    PamSidePayloadRecord* const sideRecord,
    const void* const elementConfiguration,
    const std::int32_t blockType,
    const std::uint8_t applyInputWindow,
    const PamSegmentSumKernel segmentKernel,
    const PamSidePayloadScales& scales) noexcept
{
    if (blockType < 0 || blockType > 3)
        return;

    const bool eightRowMode = blockType == 2;
    const std::size_t planOffset = eightRowMode ? 0x28u : 0x20u;
    const void* const plan = loadField<const void*>(elementConfiguration, planOffset);

    if (eightRowMode) {
        for (std::uint32_t row = 0; row < kPamSidePayloadRows; ++row) {
            const std::uint16_t* const initialDescriptor =
                loadField<const std::uint16_t*>(plan, 0);
            const std::uint32_t rowWidth = initialDescriptor[0];
            float* const rowSamples = workSamples +
                static_cast<std::ptrdiff_t>(rowWidth * row);
            if (applyInputWindow != 0)
                prepareAnalysisWindow(rowSamples, plan,
                                      static_cast<std::int32_t>(rowWidth));

            const std::uint16_t* const descriptor =
                loadField<const std::uint16_t*>(plan, 0);
            const std::uint32_t segmentCount = descriptor[1];
            const std::size_t rowOffset =
                static_cast<std::size_t>(row) * kPamSidePayloadRowCapacity;
            accumulateSegments(rowSamples, descriptor, segmentCount,
                               sideRecord->segmentSquares + rowOffset,
                               segmentKernel);
            scaleAndGate(blockValues + rowOffset,
                         sideRecord->denominatorValues + rowOffset,
                         segmentCount, scales);
        }
        return;
    }

    if (applyInputWindow != 0) {
        const std::uint16_t* const initialDescriptor =
            loadField<const std::uint16_t*>(plan, 0);
        prepareAnalysisWindow(workSamples, plan, initialDescriptor[0]);
    }

    const std::uint16_t* const descriptor = loadField<const std::uint16_t*>(plan, 0);
    const std::uint32_t segmentCount = descriptor[1];
    accumulateSegments(workSamples, descriptor, segmentCount,
                       sideRecord->segmentSquares, segmentKernel);
    scaleAndGate(blockValues, sideRecord->denominatorValues,
                 segmentCount, scales);
}

}  // namespace catb::aac::recovered
