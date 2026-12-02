#include "analysis_source_planes.h"

#include "backend_six_runtime.h"
#include "pam_indexed_scaling.h"

#include "detail/portable_numeric.h"

#include <cmath>

#include <cstddef>
#include <cstdint>
#include <cstring>
// #include <emmintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(std::uintptr_t) == 8);

const void* Address(const void* base, std::int64_t bytes) noexcept
{
    return reinterpret_cast<const void*>(reinterpret_cast<std::uintptr_t>(base) +
                                          static_cast<std::uintptr_t>(bytes));
}

void* Address(void* base, std::int64_t bytes) noexcept
{
    return reinterpret_cast<void*>(reinterpret_cast<std::uintptr_t>(base) +
                                    static_cast<std::uintptr_t>(bytes));
}

template <typename T>
T Read(const void* base, std::int64_t bytes) noexcept
{
    T value;
    std::memcpy(&value, Address(base, bytes), sizeof(value));
    return value;
}

void WriteSample(void* base, std::int64_t index, float value) noexcept
{
    std::memcpy(Address(base, index * 4), &value, sizeof(value));
}

float Sample(const void* base, std::int64_t index) noexcept
{
    return Read<float>(base, index * 4);
}

std::int32_t WrapMultiply(std::int32_t first, std::int32_t second) noexcept
{
    const std::uint32_t product = static_cast<std::uint32_t>(first) *
                                  static_cast<std::uint32_t>(second);
    std::int32_t result;
    std::memcpy(&result, &product, sizeof(result));
    return result;
}

float Square(float value) noexcept
{
    /* Retained SSE square operation. */
    return detail::MultiplyFloat32(value, value);
}

float SquaredPair(float first, float second) noexcept
{
    /* Retained SSE order: first^2 + second^2. */
    return detail::AddFloat32(detail::MultiplyFloat32(first, first),
                              detail::MultiplyFloat32(second, second));
}

void SquareBatch(const void* source, void* destination,
                 std::int64_t start, std::uint32_t width) noexcept
{
    float values[16];
    for (std::uint32_t lane = 0; lane < width; ++lane)
        values[lane] = Sample(source, start + lane);
    for (std::uint32_t lane = 0; lane < width; ++lane)
        WriteSample(destination, start + lane, Square(values[lane]));
}

void SquaredPairBatch(const void* first, const void* second, void* destination,
                      std::int64_t start) noexcept
{
    float firstValues[8];
    float secondValues[8];
    for (std::uint32_t lane = 0; lane < 8; ++lane)
        firstValues[lane] = Sample(first, start + lane);
    for (std::uint32_t lane = 0; lane < 8; ++lane)
        secondValues[lane] = Sample(second, start + lane);
    for (std::uint32_t lane = 0; lane < 8; ++lane) {
        WriteSample(destination, start + lane,
                    SquaredPair(firstValues[lane], secondValues[lane]));
    }
}

// Ordinary 8-sample batches retain the native load-all-before-store order.
void SquaredPairBatchIntermediate(const void* first, const void* second,
                                  void* destination, std::int64_t start) noexcept
{
    float firstValues[8];
    float secondValues[8];
    float results[8];
    for (int lane = 0; lane < 8; ++lane) {
        firstValues[lane] = Sample(first, start + lane);
        secondValues[lane] = Sample(second, start + lane);
    }
    for (int lane = 0; lane < 8; ++lane)
        results[lane] = detail::AddFloat32(
            detail::MultiplyFloat32(secondValues[lane], secondValues[lane]),
            detail::MultiplyFloat32(firstValues[lane], firstValues[lane]));
    for (int lane = 0; lane < 8; ++lane)
        WriteSample(destination, start + lane, results[lane]);
}

// Ordinary 16-sample batches retain the native source-load order.
void SquaredPairBatchFive(const void* first, const void* second,
                          void* destination, std::int64_t start) noexcept
{
    float firstValues[16];
    float secondValues[16];
    float results[16];
    for (int lane = 0; lane < 16; ++lane)
        secondValues[lane] = Sample(second, start + lane);
    for (int lane = 0; lane < 16; ++lane)
        firstValues[lane] = Sample(first, start + lane);
    for (int lane = 0; lane < 16; ++lane)
        results[lane] = detail::AddFloat32(
            detail::MultiplyFloat32(firstValues[lane], firstValues[lane]),
            detail::MultiplyFloat32(secondValues[lane], secondValues[lane]));
    for (int lane = 0; lane < 16; ++lane)
        WriteSample(destination, start + lane, results[lane]);
}

void SquaredPairBatchSix(const void* first, const void* second, void* destination,
                         std::int64_t start, std::uint32_t width) noexcept
{
    float firstValues[16], secondValues[16];
    for (std::uint32_t lane = 0; lane < width; ++lane)
        secondValues[lane] = Sample(second, start + lane);
    for (std::uint32_t lane = 0; lane < width; ++lane)
        firstValues[lane] = Sample(first, start + lane);
    for (std::uint32_t lane = 0; lane < width; ++lane) {
        WriteSample(destination, start + lane,
                    std::fma(firstValues[lane], firstValues[lane],
                             Square(secondValues[lane])));
    }
}

void WriteStridedPair(const void* first, const void* second,
                      std::int64_t sourceIndex, void* destination,
                      std::int64_t destinationIndex) noexcept
{
    const float a = Sample(first, sourceIndex);
    const float b = Sample(second, sourceIndex);
    WriteSample(destination, destinationIndex, SquaredPair(b, a));
}

}  // namespace

std::int32_t SquarePamFloatBufferSelectorZero(
    const float* source, float* destination, std::int32_t count) noexcept
{
    if (source == nullptr || destination == nullptr)
        return -8;
    if (count < 1)
        return -6;

    std::int64_t index = 0;
    bool scalarOnly = true;
    if (count > 15) {
        const std::uintptr_t alignment = reinterpret_cast<std::uintptr_t>(source) & 15u;
        if ((alignment & 3u) == 0) {
            const std::int32_t prefix = alignment == 0
                ? 0 : static_cast<std::int32_t>((16u - alignment) >> 2);
            if (prefix + 16 <= count) {
                scalarOnly = false;
                const std::int32_t end = count - ((count - prefix) & 15);
                for (; index < prefix; ++index)
                    WriteSample(destination, index, Square(Sample(source, index)));
                for (; index < end; index += 16)
                    SquareBatch(source, destination, index, 16);
            }
        }
    }
    if (!scalarOnly) {
        for (; index + 4 <= count; index += 4)
            SquareBatch(source, destination, index, 4);
    }
    for (; index < count; ++index)
        WriteSample(destination, index, Square(Sample(source, index)));
    return 0;
}

std::int32_t SumSquaredPamFloatBuffersSelectorZero(
    const float* first, const float* second, float* destination,
    std::int32_t count) noexcept
{
    if (first == nullptr || second == nullptr || destination == nullptr)
        return -8;
    if (count < 1)
        return -6;

    std::int64_t index = 0;
    if (count > 7) {
        const std::uintptr_t alignment = reinterpret_cast<std::uintptr_t>(second) & 15u;
        if ((alignment & 3u) == 0) {
            const std::int32_t prefix = alignment == 0
                ? 0 : static_cast<std::int32_t>((16u - alignment) >> 2);
            if (prefix + 8 <= count) {
                const std::int32_t end = count - ((count - prefix) & 7);
                for (; index < prefix; ++index) {
                    const float a = Sample(first, index);
                    const float b = Sample(second, index);
                    WriteSample(destination, index, SquaredPair(a, b));
                }
                for (; index < end; index += 8)
                    SquaredPairBatch(first, second, destination, index);
            }
        }
    }
    for (; index < count; ++index) {
        const float a = Sample(first, index);
        const float b = Sample(second, index);
        WriteSample(destination, index, SquaredPair(a, b));
    }
    return 0;
}

std::int32_t SumSquaredPamFloatBuffers(
    const float* first, const float* second, float* destination,
    std::int32_t count) noexcept
{
    const std::int32_t backend = NativeAnalysisBackendSelector();
    if (backend == 0)
        return SumSquaredPamFloatBuffersSelectorZero(first, second, destination, count);
    if (first == nullptr || second == nullptr || destination == nullptr)
        return -8;
    if (count < 1)
        return -6;
    if (backend >= 1 && backend <= 4) {
        std::int64_t index = 0;
        for (; index + 8 <= count; index += 8)
            SquaredPairBatchIntermediate(first, second, destination, index);
        for (; index < count; ++index) {
            const float a = Sample(first, index);
            const float b = Sample(second, index);
            WriteSample(destination, index, SquaredPair(b, a));
        }
        return 0;
    }
    if (backend == 5) {
        std::int64_t index = 0;
        if (count >= 16) {
            const std::uintptr_t alignment = reinterpret_cast<std::uintptr_t>(second) & 31u;
            if ((alignment & 3u) == 0) {
                const std::int32_t prefix = alignment == 0 ? 0 :
                    static_cast<std::int32_t>((32u - alignment) >> 2);
                if (prefix + 16 <= count) {
                    const std::int32_t end = count - ((count - prefix) & 15);
                    for (; index < prefix; ++index) {
                        const float a = Sample(first, index);
                        const float b = Sample(second, index);
                        WriteSample(destination, index, SquaredPair(a, b));
                    }
                    for (; index < end; index += 16)
                        SquaredPairBatchFive(first, second, destination, index);
                }
            }
        }
        for (; index < count; ++index) {
            const float a = Sample(first, index);
            const float b = Sample(second, index);
            WriteSample(destination, index, SquaredPair(a, b));
        }
        return 0;
    }
    if (backend != 6)
        return -15;

    // Native 004FA0 retains a rounded second^2 and fuses first*first+second^2
    // in the prefix, packed body, and tail. Its alignment follows source two.
    std::int64_t index = 0;
    bool scalarOnly = true;
    if (count >= 16) {
        const std::uintptr_t alignment = reinterpret_cast<std::uintptr_t>(second) & 31u;
        if ((alignment & 3u) == 0) {
            const std::int32_t prefix = alignment == 0 ? 0 :
                static_cast<std::int32_t>((32u - alignment) >> 2);
            if (prefix + 16 <= count) {
                scalarOnly = false;
                const std::int32_t end = count - ((count - prefix) & 15);
                for (; index < prefix; ++index)
                    SquaredPairBatchSix(first, second, destination, index, 1);
                for (; index < end; index += 16)
                    SquaredPairBatchSix(first, second, destination, index, 16);
            }
        }
    }
    if (!scalarOnly) {
        for (; index + 8 <= count; index += 8)
            SquaredPairBatchSix(first, second, destination, index, 8);
    }
    for (; index < count; ++index)
        SquaredPairBatchSix(first, second, destination, index, 1);
    return 0;
}

void SumStridedPamPowerPlanesSelectorZero(
    const void* sourcePointers, std::int32_t sourceStride,
    float* destination, std::int32_t destinationStride,
    std::int32_t count) noexcept
{
    if (sourceStride == 1 && destinationStride == 1) {
        (void)SumSquaredPamFloatBuffers(
            Read<const float*>(sourcePointers, 0),
            Read<const float*>(sourcePointers, 8), destination, count);
        return;
    }

    std::int32_t completed = 0;
    if (count > 3) {
        const void* const first = Read<const void*>(sourcePointers, 0);
        const void* const second = Read<const void*>(sourcePointers, 8);
        const std::int64_t sourceDouble = WrapMultiply(sourceStride, 2);
        const std::int64_t sourceTriple = WrapMultiply(sourceStride, 3);
        const std::int64_t destinationDouble = WrapMultiply(destinationStride, 2);
        const std::int64_t destinationTriple = WrapMultiply(destinationStride, 3);
        const std::int32_t blocks = (count - 4) / 4 + 1;
        completed = WrapMultiply(blocks, 4);
        std::int64_t sourceCursor = sourceStride;
        std::int64_t destinationCursor = destinationDouble;
        for (std::int32_t block = 0; block < blocks; ++block) {
            WriteStridedPair(first, second, sourceCursor - sourceStride,
                             destination, destinationCursor - destinationDouble);
            WriteStridedPair(first, second, sourceCursor,
                             destination, destinationCursor + destinationStride - destinationDouble);
            WriteStridedPair(first, second, sourceCursor + sourceDouble - sourceStride,
                             destination, destinationCursor);
            WriteStridedPair(first, second, sourceCursor + sourceTriple - sourceStride,
                             destination, destinationCursor + destinationTriple - destinationDouble);
            sourceCursor += WrapMultiply(sourceStride, 4);
            destinationCursor += WrapMultiply(destinationStride, 4);
        }
    }
    if (completed < count) {
        // The original reloads both pointer words after its four-element loop.
        const void* const first = Read<const void*>(sourcePointers, 0);
        const void* const second = Read<const void*>(sourcePointers, 8);
        std::int64_t sourceIndex = WrapMultiply(completed, sourceStride);
        std::int64_t destinationIndex = WrapMultiply(completed, destinationStride);
        for (std::int32_t index = completed; index < count; ++index) {
            WriteStridedPair(first, second, sourceIndex, destination, destinationIndex);
            sourceIndex += sourceStride;
            destinationIndex += destinationStride;
        }
    }
}

void BuildAnalysisModelSourcePlanesSelectorZero(
    AnalysisInputChannel* const* channels, std::uint32_t channelCount,
    const std::uint32_t* sequenceCodes, bool separateOutputs) noexcept
{
    // Raw image evidence: 6372A8 DWORD 40000000, captured without a formula.
    constexpr float singlePlaneScale = 2.0f;
    constexpr std::int32_t fullSamples = 1024;
    constexpr std::int32_t shortSamples = 128;
    for (std::uint32_t index = 0; index < channelCount; ++index) {
        AnalysisInputChannel* const channel = channels[index];
        if (!separateOutputs) {
            (void)SquarePamFloatBufferSelectorZero(
                channel->transformed, channel->plane1e0, fullSamples);
            (void)ScalePamFloatBufferSelectorZero(
                channel->plane1e0, singlePlaneScale, channel->plane1e0, fullSamples);
        } else {
            SumStridedPamPowerPlanesSelectorZero(
                &channel->transformed, 1, channel->plane1e0, 1, fullSamples);
        }
        if (channel->extraAnalysisBank != 0 || channel->currentMarkers != 0 ||
            sequenceCodes[index] == 2) {
            for (std::uint32_t row = 0; row < 8; ++row) {
                float* const output = channel->segmentPlanes[row];
                if (!separateOutputs) {
                    (void)SquarePamFloatBufferSelectorZero(
                        channel->segmentInputs[row][0], output, shortSamples);
                    (void)ScalePamFloatBufferSelectorZero(
                        output, singlePlaneScale, output, shortSamples);
                } else {
                    (void)SumSquaredPamFloatBuffers(
                        channel->segmentInputs[row][0], channel->segmentInputs[row][1],
                        output, shortSamples);
                }
            }
        }
    }
}

}  // namespace catb::aac::recovered
