#include "analysis_window.h"
#include "analysis_transform.h"

#include <cstddef>
#include <cstring>

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(void*) == 8);
static_assert(sizeof(float) == 4);
static_assert(sizeof(int) == 4);
static_assert(sizeof(AnalysisWindowCoefficients) == 0x10);
static_assert(sizeof(AnalysisTransformDescriptor) == 0x30);
static_assert(offsetof(AnalysisWindowState, shapes) == 0x08);
static_assert(offsetof(AnalysisWindowState, history) == 0x28);
static_assert(offsetof(AnalysisWindowState, historyElements) == 0x30);
static_assert(offsetof(AnalysisWindowState, previousShape) == 0x38);
static_assert(offsetof(AnalysisWindowState, channelCount) == 0x40);
static_assert(offsetof(AnalysisWindowState, fullTransform) == 0x48);
static_assert(offsetof(AnalysisWindowState, segmentTransform) == 0x78);
static_assert(sizeof(AnalysisWindowState) == 0xA8);

template <class T>
T load(const void* object, std::size_t offset)
{
    T value;
    std::memcpy(&value, static_cast<const std::uint8_t*>(object) + offset,
                sizeof(value));
    return value;
}

int signedBits(std::uint32_t value)
{
    return value <= 0x7FFFFFFFu ? static_cast<int>(value)
                              : -1 - static_cast<int>(~value);
}

float* shapeCoefficients(AnalysisWindowState* state, std::uint32_t shape,
                         bool segment)
{
    return load<float*>(state, (segment ? 0x08u : 0x10u) +
                                   static_cast<std::size_t>(shape) * 0x10u);
}

void multiply(float* input, float* coefficients, int coefficientStride,
              float* output, std::uint32_t count,
              const AnalysisWindowBindings& bindings)
{
    MultiplyStridedElements(input, 1, coefficients, coefficientStride,
                            output, 1, signedBits(count),
                            bindings.unitStrideMultiply);
}

template <class Transform>
void transformPreparedBuffers(AnalysisWindowState* state,
                              std::uint32_t sequenceCode, float* first,
                              float* second, Transform transform)
{
    if (sequenceCode == 2) {
        for (std::uint32_t block = 0; block < 8; ++block) {
            // The descriptor may change during a callback. Reload its length
            // for every block, and keep the original low-32-bit product.
            const std::uint32_t offset = block * load<std::uint32_t>(state, 0x78);
            (void)transform(&state->segmentTransform, first + offset,
                            second + offset);
        }
    } else {
        (void)transform(&state->fullTransform, first, second);
    }
}

}  // namespace

void SwapStridedSampleBits(float* first, int firstStride,
                           float* second, int secondStride, int count)
{
    for (int remaining = count; remaining > 0; --remaining) {
        const std::uint32_t firstBits = load<std::uint32_t>(first, 0);
        const std::uint32_t secondBits = load<std::uint32_t>(second, 0);
        std::memcpy(first, &secondBits, sizeof(secondBits));
        std::memcpy(second, &firstBits, sizeof(firstBits));
        first += static_cast<std::int64_t>(firstStride);
        second += static_cast<std::int64_t>(secondStride);
    }
}

std::uint32_t PrepareAnalysisWindows(
    AnalysisWindowState* state, std::uint32_t channelIndex,
    std::uint32_t sequenceCode, std::uint32_t currentShape,
    float* first, float* second, const AnalysisWindowBindings& bindings)
{
    const std::uint32_t fullCount = load<std::uint32_t>(state, 0x48);
    const std::uint32_t halfGap =
        (fullCount - load<std::uint32_t>(state, 0x78)) >> 1;
    if (static_cast<std::uint64_t>(channelIndex) >=
            load<std::uint64_t>(state, 0x40) ||
        currentShape >= 2 || sequenceCode >= 4) {
        return 0xFFFFFFFEu;
    }

    const std::uint32_t historyOffset = fullCount * channelIndex;
    float* const history = load<float*>(state, 0x28) + historyOffset;

    if (sequenceCode == 2) {
        alignas(16) float scratch[1152];
        const std::size_t copyBytes =
            static_cast<std::size_t>(fullCount - halfGap) * sizeof(float);
        std::memmove(scratch, history + halfGap, copyBytes);
        const std::uint64_t inputOffset =
            static_cast<std::uint64_t>(load<std::uint32_t>(state, 0x78)) + halfGap;
        std::memmove(scratch + inputOffset, first, copyBytes);
        std::memmove(history, first,
                     static_cast<std::size_t>(fullCount) * sizeof(float));

        const std::uint8_t previous =
            load<std::uint8_t*>(state, 0x38)[channelIndex];
        float* forwardCoefficients = shapeCoefficients(state, previous, true);
        float* const currentCoefficients =
            shapeCoefficients(state, currentShape, true);
        float* source = scratch;
        for (int block = 0; block < 8; ++block) {
            const std::uint32_t forwardCount = load<std::uint32_t>(state, 0x78);
            multiply(source, forwardCoefficients, 1, first, forwardCount, bindings);

            const std::uint32_t reverseCount = load<std::uint32_t>(state, 0x78);
            float* const reverseCoefficients = currentCoefficients +
                (static_cast<std::int64_t>(reverseCount) - 1);
            multiply(source + reverseCount, reverseCoefficients, -1, second,
                     reverseCount, bindings);

            const std::uint32_t step = load<std::uint32_t>(state, 0x78);
            source += step;
            first += step;
            second += step;
            forwardCoefficients = currentCoefficients;
        }
    } else {
        SwapStridedSampleBits(first, 1, history, 1, signedBits(fullCount));
        const std::uint8_t previous =
            load<std::uint8_t*>(state, 0x38)[channelIndex];
        float* forwardCoefficients;
        std::uint32_t forwardCount;
        if (sequenceCode == 3) {
            forwardCoefficients = shapeCoefficients(state, previous, true);
            bindings.processRegion(first, signedBits(halfGap));
            forwardCount = load<std::uint32_t>(state, 0x78);
            first += halfGap;
        } else {
            forwardCoefficients = shapeCoefficients(state, previous, false);
            forwardCount = load<std::uint32_t>(state, 0x48);
        }
        multiply(first, forwardCoefficients, 1, first, forwardCount, bindings);

        if (sequenceCode == 1) {
            float* const currentCoefficients =
                shapeCoefficients(state, currentShape, true);
            std::memmove(second, history,
                         static_cast<std::size_t>(halfGap) * sizeof(float));
            const std::uint32_t reverseCount = load<std::uint32_t>(state, 0x78);
            multiply(history + halfGap,
                     currentCoefficients +
                         (static_cast<std::int64_t>(reverseCount) - 1),
                     -1, second + halfGap, reverseCount, bindings);
            const std::uint64_t tailOffset =
                static_cast<std::uint64_t>(load<std::uint32_t>(state, 0x78)) + halfGap;
            bindings.processRegion(second + tailOffset, signedBits(halfGap));
        } else {
            const std::uint32_t reverseCount = load<std::uint32_t>(state, 0x48);
            float* const currentCoefficients =
                shapeCoefficients(state, currentShape, false);
            multiply(history,
                     currentCoefficients +
                         (static_cast<std::int64_t>(reverseCount) - 1),
                     -1, second, reverseCount, bindings);
        }
    }

    load<std::uint8_t*>(state, 0x38)[channelIndex] =
        static_cast<std::uint8_t>(currentShape);
    return 0;
}

std::uint32_t AnalyzeWindowedDualBuffers(
    AnalysisWindowState* state, std::uint32_t channelIndex,
    std::uint32_t currentShape, std::uint32_t sequenceCode,
    float* first, float* second, const AnalysisWindowBindings& bindings,
    AnalysisBufferTransform transform)
{
    const std::uint32_t status = PrepareAnalysisWindows(
        state, channelIndex, sequenceCode, currentShape, first, second, bindings);
    if (status == 0)
        transformPreparedBuffers(state, sequenceCode, first, second, transform);
    return status;
}

std::uint32_t AnalyzeWindowedSingleBuffer(
    AnalysisWindowState* state, std::uint32_t channelIndex,
    std::uint32_t currentShape, std::uint32_t sequenceCode,
    float* samples, const AnalysisWindowBindings& bindings,
    AnalysisBufferTransform transform)
{
    alignas(16) float second[1152];
    const std::uint32_t status = PrepareAnalysisWindows(
        state, channelIndex, sequenceCode, currentShape, samples, second, bindings);
    if (status == 0)
        transformPreparedBuffers(state, sequenceCode, samples, second, transform);
    return status;
}

std::uint32_t AnalyzeWindowedDualBuffers(
    AnalysisWindowState* state, std::uint32_t channelIndex,
    std::uint32_t currentShape, std::uint32_t sequenceCode,
    float* first, float* second, const AnalysisWindowBindings& bindings,
    const AnalysisNumericalBindings& numerical)
{
    const std::uint32_t status = PrepareAnalysisWindows(
        state, channelIndex, sequenceCode, currentShape, first, second, bindings);
    if (status == 0) {
        transformPreparedBuffers(state, sequenceCode, first, second,
            [&numerical](AnalysisTransformDescriptor* descriptor, float* a, float* b) {
                return RunDualBufferAnalysisTransform(descriptor, a, b, numerical);
            });
    }
    return status;
}

std::uint32_t AnalyzeWindowedSingleBuffer(
    AnalysisWindowState* state, std::uint32_t channelIndex,
    std::uint32_t currentShape, std::uint32_t sequenceCode,
    float* samples, const AnalysisWindowBindings& bindings,
    const AnalysisNumericalBindings& numerical)
{
    alignas(16) float second[1152];
    const std::uint32_t status = PrepareAnalysisWindows(
        state, channelIndex, sequenceCode, currentShape, samples, second, bindings);
    if (status == 0) {
        transformPreparedBuffers(state, sequenceCode, samples, second,
            [&numerical](AnalysisTransformDescriptor* descriptor, float* a, float* b) {
                return RunSingleBufferAnalysisTransform(descriptor, a, b, numerical);
            });
    }
    return status;
}

}  // namespace catb::aac::recovered
