#include "psychoacoustic_constraints.h"
#include "detail/portable_numeric.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
// #include <xmmintrin.h>  // Retained CPU-specific dependency.

namespace {

static_assert(sizeof(float) == 4, "recovered constraint kernels require binary32 floats");
static_assert(sizeof(std::int32_t) == 4, "recovered constraint kernels require 32-bit cursors");
static_assert(sizeof(std::uint16_t) == 2, "recovered segment lengths require 16-bit entries");

#if 0  // Retained original inline-assembly and SSE scalar implementations.
float multiplyScalar(const float left, const float right) noexcept
{
#if defined(__GNUC__) && (defined(__i386__) || defined(__x86_64__))
    float result = left;
    __asm__ volatile("mulss %1, %0" : "+x"(result) : "x"(right));
    return result;
#else
    return _mm_cvtss_f32(_mm_mul_ss(_mm_set_ss(left), _mm_set_ss(right)));
#endif
}
float addScalar(const float left, const float right) noexcept
{
#if defined(__GNUC__) && (defined(__i386__) || defined(__x86_64__))
    float result = left;
    __asm__ volatile("addss %1, %0" : "+x"(result) : "x"(right));
    return result;
#else
    return _mm_cvtss_f32(_mm_add_ss(_mm_set_ss(left), _mm_set_ss(right)));
#endif
}
float maxGateCompare(const float gate, const float value) noexcept
{
    return _mm_comile_ss(_mm_set_ss(gate), _mm_set_ss(value)) != 0
        ? value : gate;
}
#endif

float multiplyScalar(const float left, const float right) noexcept
{
    /* Retained MULSS/inline assembly implementation. */
    return catb::aac::recovered::detail::MultiplyFloat32(left, right);
}

float addScalar(const float left, const float right) noexcept
{
    /* Retained ADDSS/inline assembly implementation. */
    return catb::aac::recovered::detail::AddFloat32(left, right);
}

float maxGateCompare(const float gate, const float value) noexcept
{
    return !(gate > value) ? value : gate;
}

std::int32_t signedFromBits(const std::uint32_t bits) noexcept
{
    if (bits <= 0x7fffffffu)
        return static_cast<std::int32_t>(bits);
    return -1 - static_cast<std::int32_t>(~bits);
}

float loadFloat(const std::uint8_t* const address) noexcept
{
    float value;
    std::memcpy(&value, address, sizeof(value));
    return value;
}

std::int32_t wrappedAdd(const std::int32_t left, const std::uint16_t right) noexcept
{
    const std::uint32_t sum = static_cast<std::uint32_t>(left) +
                              static_cast<std::uint32_t>(right);
    return signedFromBits(sum);
}

}  // namespace

namespace catb::aac::recovered {

void ApplyBlockCoefficientWindow(
    float* const block,
    const BlockCoefficientWindowBindings& bindings) noexcept
{
    if (bindings.sampleCount <= 0)
        return;

    for (std::int32_t index = 0; index < bindings.sampleCount; ++index) {
        const float coefficient = bindings.coefficientBase[index];
        float& sample = block[static_cast<std::ptrdiff_t>(bindings.firstSample) + index];
        sample = multiplyScalar(coefficient, sample);
    }
}

void ApplyChannelCoefficientWindow(
    float* const block,
    const std::int32_t sampleCount,
    const ChannelCoefficientWindowBindings& bindings) noexcept
{
    if (bindings.state == nullptr || bindings.state[0] != 1 || sampleCount <= 0)
        return;

    const std::ptrdiff_t modeOffset = static_cast<std::ptrdiff_t>(bindings.mode) * 0x1cc;
    const std::uint8_t* const coefficientBytes =
        bindings.state + modeOffset + 0x790;

    for (std::int32_t index = 0; index < sampleCount; ++index) {
        const float coefficient = loadFloat(coefficientBytes +
                                            static_cast<std::ptrdiff_t>(index) * 4);
        block[index] = multiplyScalar(coefficient, block[index]);
    }
}

std::int32_t AccumulateSegmentSquares(
    const float* const source,
    const SegmentLengthBindings& bindings,
    std::int32_t* const cursor,
    float* const segmentSums) noexcept
{
    std::int32_t current = *cursor;
    for (std::int32_t segment = 0; segment < bindings.segmentCount; ++segment) {
        const std::uint16_t length = bindings.lengths[segment];
        const float* const segmentSource = source +
            static_cast<std::ptrdiff_t>(current);
        float sum = 0.0f;
        for (std::uint16_t sample = 0; sample < length; ++sample) {
            const float value = segmentSource[sample];
            sum = addScalar(sum, multiplyScalar(value, value));
        }
        segmentSums[segment] = sum;
        current = wrappedAdd(current, length);
    }

    *cursor = current;
    return current;
}

void ScaleStridedValues(
    const float* const source,
    const std::int32_t sourceStride,
    const float scale,
    float* const destination,
    const std::int32_t destinationStride,
    const std::int32_t count) noexcept
{
    if (count <= 0)
        return;

    for (std::int32_t index = 0; index < count; ++index) {
        const std::ptrdiff_t sourceOffset =
            static_cast<std::ptrdiff_t>(index) * sourceStride;
        const std::ptrdiff_t destinationOffset =
            static_cast<std::ptrdiff_t>(index) * destinationStride;
        destination[destinationOffset] =
            multiplyScalar(source[sourceOffset], scale);
    }
}

void ApplyMaxGate(
    const float* const source,
    const std::int32_t sourceStride,
    const float* const gateValue,
    float* const destination,
    const std::int32_t destinationStride,
    const std::int32_t count) noexcept
{
    if (count <= 0)
        return;

    const float gate = *gateValue;
    for (std::int32_t index = 0; index < count; ++index) {
        const std::ptrdiff_t sourceOffset =
            static_cast<std::ptrdiff_t>(index) * sourceStride;
        const std::ptrdiff_t destinationOffset =
            static_cast<std::ptrdiff_t>(index) * destinationStride;
        destination[destinationOffset] = maxGateCompare(gate, source[sourceOffset]);
    }
}

std::int32_t BuildBlockConstraintRow(
    float* const block,
    const BlockConstraintRowBindings& bindings,
    float* const segmentSums,
    float* const rowValues,
    const UnitStrideAliasedPostProcessor postProcessor) noexcept
{
    ApplyBlockCoefficientWindow(block, bindings.blockCoefficients);
    ApplyChannelCoefficientWindow(
        block, bindings.channelSampleCount, bindings.channelCoefficients);

    std::int32_t cursor = 0;
    const std::int32_t finalCursor = AccumulateSegmentSquares(
        block, bindings.segments, &cursor, segmentSums);
    ScaleStridedValues(
        segmentSums, 1, bindings.scale, rowValues, 1, bindings.segments.segmentCount);
    postProcessor(rowValues, bindings.segments.segmentCount, bindings.maxGate, 0);
    return finalCursor;
}

}  // namespace catb::aac::recovered
