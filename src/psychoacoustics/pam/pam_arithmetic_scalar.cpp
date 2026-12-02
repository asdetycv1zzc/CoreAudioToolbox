#include "pam_arithmetic.h"

#include "detail/portable_numeric.h"
#include "pam_indexed_scaling.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>

namespace catb::aac::recovered {
namespace {

constexpr std::int32_t kMaximumInteger = 0x7fffffff;
constexpr std::int32_t kMinimumInteger = (-0x7fffffff - 1);

struct BlockRange {
    std::uint64_t prefix = 0;
    std::uint64_t end = 0;
};

// Preserve the original scalar-prefix / block / tail access order. This matters
// when callers intentionally pass overlapping input and output buffers.
BlockRange alignedBlocks(const void* address, const std::uint64_t count,
                         const std::uint32_t blockLength) noexcept
{
    if (count < blockLength)
        return {};
    const std::uint32_t misalignment = static_cast<std::uint32_t>(
        reinterpret_cast<std::uintptr_t>(address) & 0xfu);
    if ((misalignment & 3u) != 0)
        return {};
    const std::uint32_t prefix = misalignment == 0
        ? 0u : (16u - misalignment) >> 2;
    if (count < static_cast<std::uint64_t>(prefix) + blockLength)
        return {};
    return {prefix, count - ((count - prefix) & (blockLength - 1u))};
}

std::int32_t saturatingAdd(const std::int32_t first,
                           const std::int32_t second) noexcept
{
    const std::int64_t sum = static_cast<std::int64_t>(first) + second;
    if (sum > kMaximumInteger)
        return kMaximumInteger;
    if (sum < kMinimumInteger)
        return kMinimumInteger;
    return static_cast<std::int32_t>(sum);
}

std::int32_t copyWordsForward(const std::int32_t* source,
                              std::int32_t* destination,
                              const std::int32_t count) noexcept
{
    return CopyPamFourByteBufferSelectorZero(source, destination, count);
}

std::int32_t truncatePamFloat(const float value) noexcept
{
    if (value > 2147483520.0f)
        return kMaximumInteger;
    const float lower = -2147483648.0f;
    const float upper = 2147483520.0f;
    const float clampedLow = detail::MaxFloat32SecondOnTie(lower, value);
    const float clamped = detail::MinFloat32SecondOnTie(upper, clampedLow);
    return detail::TruncateFloatToInt32(clamped);
}

void loadFloatBlock(const float* source, const std::uint64_t index,
                    float* values, const std::size_t count) noexcept
{
    for (std::size_t lane = 0; lane < count; ++lane)
        values[lane] = source[index + lane];
}

void storeFloatBlock(float* destination, const std::uint64_t index,
                     const float* values, const std::size_t count) noexcept
{
    for (std::size_t lane = 0; lane < count; ++lane)
        destination[index + lane] = values[lane];
}

void combineFloatBlock(const float* first, const float* second,
                       float* destination, const std::uint64_t index,
                       const std::size_t count, const bool subtract) noexcept
{
    std::array<float, 16> firstValues{};
    std::array<float, 16> secondValues{};
    std::array<float, 16> results{};
    loadFloatBlock(first, index, firstValues.data(), count);
    loadFloatBlock(second, index, secondValues.data(), count);
    for (std::size_t lane = 0; lane < count; ++lane) {
        results[lane] = subtract
            ? detail::SubtractFloat32(secondValues[lane], firstValues[lane])
            : detail::AddFloat32(firstValues[lane], secondValues[lane]);
    }
    storeFloatBlock(destination, index, results.data(), count);
}

std::int32_t combinePamFloatBuffersBackendSix(
    const float* first, const float* second, float* destination,
    const std::int32_t count, const bool subtract) noexcept
{
    if (first == nullptr || second == nullptr || destination == nullptr)
        return -8;
    if (count <= 0)
        return -6;

    const std::uint32_t length = static_cast<std::uint32_t>(count);
    std::uint32_t prefix = 0;
    std::uint32_t blockEnd = 0;
    bool scalarOnly = length < 16u;
    if (!scalarOnly && length < 0x39u) {
        blockEnd = length & 0xfffffff0u;
    } else if (!scalarOnly) {
        const std::uint32_t misalignment = static_cast<std::uint32_t>(
            reinterpret_cast<std::uintptr_t>(destination) & 0x1fu);
        if (misalignment != 0) {
            if ((misalignment & 3u) != 0)
                scalarOnly = true;
            else
                prefix = (0x20u - misalignment) >> 2;
        }
        if (!scalarOnly && length < prefix + 16u)
            scalarOnly = true;
        if (!scalarOnly)
            blockEnd = length - ((length - prefix) & 0xfu);
    }

    if (scalarOnly) {
        for (std::uint32_t index = 0; index < length; ++index) {
            const float left = first[index];
            const float right = second[index];
            destination[index] = subtract
                ? detail::SubtractFloat32(right, left)
                : detail::AddFloat32(left, right);
        }
        return 0;
    }

    for (std::uint32_t index = 0; index < prefix; ++index) {
        const float left = first[index];
        const float right = second[index];
        destination[index] = subtract
            ? detail::SubtractFloat32(right, left)
            : detail::AddFloat32(left, right);
    }
    for (std::uint32_t index = prefix; index < blockEnd; index += 16)
        combineFloatBlock(first, second, destination, index, 16, subtract);

    const std::uint32_t tailCount = length - blockEnd;
    const std::uint32_t blockTailCount = tailCount & 0xfffffff8u;
    for (std::uint32_t offset = 0; offset < blockTailCount; offset += 8)
        combineFloatBlock(first, second, destination, blockEnd + offset, 8, subtract);
    for (std::uint32_t index = blockEnd + blockTailCount; index < length; ++index) {
        const float left = first[index];
        const float right = second[index];
        destination[index] = subtract
            ? detail::SubtractFloat32(right, left)
            : detail::AddFloat32(left, right);
    }
    return 0;
}

}  // namespace

std::int32_t FillPamWordsSelectorZero(
    const std::int32_t value, std::int32_t* destination,
    const std::int32_t count) noexcept
{
    if (destination == nullptr)
        return -8;
    if (count <= 0)
        return -6;
    for (std::uint32_t index = 0; index < static_cast<std::uint32_t>(count); ++index)
        destination[index] = value;
    return 0;
}

std::int32_t AddPamFloatConstantSelectorZero(
    const float* source, const float value, float* destination,
    const std::int32_t count) noexcept
{
    if (source == nullptr || destination == nullptr)
        return -8;
    if (count <= 0)
        return -6;
    if (value == 0.0f)
        return ScalePamFloatBufferSelectorZero(source, 1.0f, destination, count);

    const std::uint64_t length = static_cast<std::uint32_t>(count);
    const BlockRange blocks = alignedBlocks(destination, length, 8);
    std::uint64_t index = 0;
    for (; index < blocks.prefix; ++index)
        destination[index] = detail::AddFloat32(source[index], value);
    for (; index < blocks.end; index += 8) {
        std::array<float, 8> input{};
        std::array<float, 8> output{};
        loadFloatBlock(source, index, input.data(), input.size());
        for (std::size_t lane = 0; lane < input.size(); ++lane)
            output[lane] = detail::AddFloat32(input[lane], value);
        storeFloatBlock(destination, index, output.data(), output.size());
    }
    for (; index < length; ++index)
        destination[index] = detail::AddFloat32(source[index], value);
    return 0;
}

std::int32_t AddPamFloatBuffersSelectorZero(
    const float* first, const float* second, float* destination,
    const std::int32_t count) noexcept
{
    if (first == nullptr || second == nullptr || destination == nullptr)
        return -8;
    if (count <= 0)
        return -6;
    const std::uint64_t length = static_cast<std::uint32_t>(count);
    const BlockRange blocks = alignedBlocks(destination, length, 8);
    std::uint64_t index = 0;
    for (; index < blocks.prefix; ++index) {
        const float firstValue = first[index];
        const float secondValue = second[index];
        destination[index] = detail::AddFloat32(firstValue, secondValue);
    }
    for (; index < blocks.end; index += 8)
        combineFloatBlock(first, second, destination, index, 8, false);
    for (; index < length; ++index) {
        const float firstValue = first[index];
        const float secondValue = second[index];
        destination[index] = detail::AddFloat32(firstValue, secondValue);
    }
    return 0;
}

std::int32_t SubtractPamFloatBuffersSelectorZero(
    const float* first, const float* second, float* destination,
    const std::int32_t count) noexcept
{
    if (first == nullptr || second == nullptr || destination == nullptr)
        return -8;
    if (count <= 0)
        return -6;
    const std::uint64_t length = static_cast<std::uint32_t>(count);
    const BlockRange blocks = alignedBlocks(destination, length, 8);
    std::uint64_t index = 0;
    for (; index < blocks.prefix; ++index) {
        const float secondValue = second[index];
        const float firstValue = first[index];
        destination[index] = detail::SubtractFloat32(secondValue, firstValue);
    }
    for (; index < blocks.end; index += 8)
        combineFloatBlock(first, second, destination, index, 8, true);
    for (; index < length; ++index) {
        const float secondValue = second[index];
        const float firstValue = first[index];
        destination[index] = detail::SubtractFloat32(secondValue, firstValue);
    }
    return 0;
}

std::int32_t AddPamFloatBuffersNative(
    const float* first, const float* second, float* destination,
    const std::int32_t count, const std::int32_t backendSelector) noexcept
{
    if (backendSelector == 0)
        return AddPamFloatBuffersSelectorZero(first, second, destination, count);
    if (backendSelector == 6)
        return combinePamFloatBuffersBackendSix(first, second, destination, count, false);
    return -15;
}

std::int32_t SubtractPamFloatBuffersNative(
    const float* first, const float* second, float* destination,
    const std::int32_t count, const std::int32_t backendSelector) noexcept
{
    if (backendSelector == 0)
        return SubtractPamFloatBuffersSelectorZero(first, second, destination, count);
    if (backendSelector == 6)
        return combinePamFloatBuffersBackendSix(first, second, destination, count, true);
    return -15;
}

std::int32_t ConvertPamFloatsToIntegersSelectorZero(
    const float* source, std::int32_t* destination,
    const std::int32_t count) noexcept
{
    if (source == nullptr || destination == nullptr)
        return -8;
    if (count <= 0)
        return -6;
    const std::uint64_t length = static_cast<std::uint32_t>(count);
    const BlockRange blocks = alignedBlocks(source, length, 4);
    std::uint64_t index = 0;
    for (; index < blocks.prefix; ++index)
        destination[index] = truncatePamFloat(source[index]);
    for (; index < blocks.end; index += 4) {
        const std::array<float, 4> values = {
            source[index], source[index + 1], source[index + 2], source[index + 3]};
        for (std::size_t lane = 0; lane < values.size(); ++lane)
            destination[index + lane] = truncatePamFloat(values[lane]);
    }
    for (; index < length; ++index)
        destination[index] = truncatePamFloat(source[index]);
    return 0;
}

std::int32_t AddPamIntegerConstantSelectorZero(
    const std::int32_t* source, const std::int32_t value,
    std::int32_t* destination, const std::int32_t count) noexcept
{
    if (source == nullptr || destination == nullptr)
        return -8;
    if (count <= 0)
        return -6;
    if (value == 0)
        return copyWordsForward(source, destination, count);
    const std::uint64_t length = static_cast<std::uint32_t>(count);
    const BlockRange blocks = alignedBlocks(destination, length, 4);
    std::uint64_t index = 0;
    for (; index < blocks.prefix; ++index)
        destination[index] = saturatingAdd(source[index], value);
    for (; index < blocks.end; index += 4) {
        const std::array<std::int32_t, 4> values = {
            source[index], source[index + 1], source[index + 2], source[index + 3]};
        for (std::size_t lane = 0; lane < values.size(); ++lane)
            destination[index + lane] = saturatingAdd(values[lane], value);
    }
    for (; index < length; ++index)
        destination[index] = saturatingAdd(source[index], value);
    return 0;
}

std::int32_t ApplyPamFloatGateSelectorZero(
    float* values, const std::int32_t count, const float gate,
    const std::int32_t mode) noexcept
{
    if (values == nullptr)
        return -8;
    if (count <= 0)
        return -6;
    if (mode != 0 && mode != 4)
        return -5;
    for (std::uint32_t index = 0; index < static_cast<std::uint32_t>(count); ++index) {
        const float input = values[index];
        values[index] = mode == 4
            ? detail::MinFloat32SecondOnTie(gate, input)
            : detail::MaxFloat32SecondOnTie(gate, input);
    }
    return 0;
}

}  // namespace catb::aac::recovered
