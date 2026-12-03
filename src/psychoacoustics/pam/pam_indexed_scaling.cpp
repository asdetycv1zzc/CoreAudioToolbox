#include "pam_indexed_scaling.h"

#include "analysis_primitives.h"
#include "pam_quantization.h"
#include "detail/portable_numeric.h"

#include <cfloat>
#include <cstdint>
#include <cstring>
// #include <immintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(float) == 4);
static_assert(sizeof(std::int32_t) == 4);
static_assert(sizeof(std::uint32_t) == 4);

constexpr std::int64_t kPackedCountOffset = 120;
constexpr float kUnityScale = 1.0f;
constexpr float kZeroScale = 0.0f;

std::int32_t signedBits(std::uint32_t bits) noexcept
{
    return bits <= 0x7fffffffu
        ? static_cast<std::int32_t>(bits)
        : -1 - static_cast<std::int32_t>(~bits);
}

std::int64_t arithmeticShiftRightFour(std::int32_t value) noexcept
{
    const std::int64_t wide = value;
    return wide >= 0 ? wide / 16 : -1 - ((-1 - wide) / 16);
}

float indexedScaleFactor(
    std::int32_t scaleValue, const PamScaledBlockBindings& tables) noexcept
{
    const bool negative = scaleValue < 0;
    const std::uint32_t productBits =
        static_cast<std::uint32_t>(scaleValue) * (negative ? 0xfffffffdu : 3u);
    // 4076C0 chooses the opposite table pair from the later integer-conversion
    // stage in DispatchPamScaledBlock.
    const float* const fractionTable = negative
        ? tables.positiveFraction : tables.negativeFraction;
    const float* const quotientTable = negative
        ? tables.positiveQuotient : tables.negativeQuotient;
    const std::uint32_t fractionIndex = productBits & 0xfu;
    const std::int64_t quotientIndex =
        arithmeticShiftRightFour(signedBits(productBits));

    return detail::MultiplyFloat32(
        fractionTable[fractionIndex], quotientTable[quotientIndex]);
}

bool orderedEqual(float left, float right) noexcept
{
#if 0  // Retained UCOMISS equality and ordered-value test.
    const int equal = _mm_ucomieq_ss(_mm_set_ss(left), _mm_set_ss(right));
    std::uint32_t bits;
    std::memcpy(&bits, &left, sizeof(bits));
    const bool ordered = (bits & 0x7fffffffu) <= 0x7f800000u;
    return equal != 0 && ordered;
#endif
    return left == right;
}

void copyForwardBytes(const unsigned char* source, unsigned char* destination,
                      std::int32_t byteCount) noexcept
{
    if (byteCount <= 0)
        return;

    const std::uint64_t length = static_cast<std::uint32_t>(byteCount);
    const std::uint32_t misalignment = static_cast<std::uint32_t>(
        reinterpret_cast<std::uintptr_t>(destination) & 0xfu);
    const std::uint32_t prefix = misalignment == 0 ? 0u : 16u - misalignment;
    std::uint64_t index = 0;

    if (length > 15 && static_cast<std::uint64_t>(prefix) + 16 <= length) {
        for (; index < prefix; ++index)
            destination[index] = source[index];

        const std::uint64_t vectorEnd =
            length - ((length - prefix) & 0xfu);
        do {
            unsigned char firstWord[8];
            unsigned char secondWord[8];
            for (std::uint32_t lane = 0; lane < 8; ++lane)
                firstWord[lane] = source[index + lane];
            for (std::uint32_t lane = 0; lane < 8; ++lane)
                secondWord[lane] = source[index + 8 + lane];
            for (std::uint32_t lane = 0; lane < 8; ++lane)
                destination[index + lane] = firstWord[lane];
            for (std::uint32_t lane = 0; lane < 8; ++lane)
                destination[index + 8 + lane] = secondWord[lane];
            index += 16;
        } while (index < vectorEnd);
    }

    for (; index < length; ++index)
        destination[index] = source[index];
}

std::int32_t copyFourByteBufferPair(
    const void* source, void* destination, std::int32_t count) noexcept
{
    if (source == nullptr || destination == nullptr)
        return -8;
    if (count < 1)
        return -6;

    const std::uint32_t byteCountBits =
        static_cast<std::uint32_t>(count) << 2;
    copyForwardBytes(reinterpret_cast<const unsigned char*>(source),
                     reinterpret_cast<unsigned char*>(destination),
                     signedBits(byteCountBits));
    return 0;
}

float multiplyScalar(float source, float multiplier) noexcept
{
#if FLT_EVAL_METHOD == 0
    return source * multiplier;
#else
    return detail::MultiplyFloat32(source, multiplier);
#endif
}

std::int32_t scaleFloatBufferSelectorZero(
    const float* source, float multiplier, float* destination,
    std::int32_t count) noexcept
{
    if (source == nullptr || destination == nullptr)
        return -8;
    if (count <= 0)
        return -6;

    if (orderedEqual(multiplier, kUnityScale))
        return copyFourByteBufferPair(source, destination, count);
    if (orderedEqual(multiplier, kZeroScale)) {
        BackendZeroAnalysisWindowBindings().processRegion(destination, count);
        return 0;
    }

    const std::uint64_t length = static_cast<std::uint32_t>(count);
    std::uint64_t index = 0;
    if (length > 7) {
        const std::uint32_t destinationMisalignment =
            static_cast<std::uint32_t>(
                reinterpret_cast<std::uintptr_t>(destination) & 0xfu);
        std::uint32_t prefix = 0;
        bool vectorPath = true;
        if (destinationMisalignment != 0) {
            if ((destinationMisalignment & 3u) != 0) {
                vectorPath = false;
            } else {
                prefix = (16u - destinationMisalignment) >> 2;
            }
        }

        if (vectorPath && static_cast<std::uint64_t>(prefix) + 8 <= length) {
            for (; index < prefix; ++index)
                destination[index] = multiplyScalar(source[index], multiplier);

            const std::uint32_t countBits = static_cast<std::uint32_t>(count);
            const std::uint64_t vectorEnd =
                countBits - ((countBits - prefix) & 7u);
            index = prefix;
            while (index < vectorEnd) {
                // Retain each eight-float read-before-write batch for aliasing.
                float sourceValues[8];
                float products[8];
                for (std::uint64_t lane = 0; lane < 8; ++lane)
                    sourceValues[lane] = source[index + lane];
                for (std::uint64_t lane = 0; lane < 8; ++lane)
                    products[lane] = multiplyScalar(
                        sourceValues[lane], multiplier);
                for (std::uint64_t lane = 0; lane < 8; ++lane)
                    destination[index + lane] = products[lane];
                index += 8;
            }
        }
    }

    for (; index < length; ++index)
        destination[index] = multiplyScalar(source[index], multiplier);
    return 0;
}

float* offsetFloatBuffer(void* buffer, std::int32_t elementOffset) noexcept
{
    const std::int64_t byteOffset = static_cast<std::int64_t>(elementOffset) * 4;
    const std::uintptr_t address = reinterpret_cast<std::uintptr_t>(buffer) +
        static_cast<std::uintptr_t>(byteOffset);
    return reinterpret_cast<float*>(address);
}

}  // namespace

std::int32_t ScalePamFloatBufferSelectorZero(
    const float* source, float multiplier, float* destination,
    std::int32_t count) noexcept
{
    return scaleFloatBufferSelectorZero(source, multiplier, destination, count);
}

std::int32_t CopyPamFourByteBufferSelectorZero(
    const void* source, void* destination, std::int32_t count) noexcept
{
    return copyFourByteBufferPair(source, destination, count);
}

void ProcessPamIndexedScales(
    std::int32_t rowStride,
    std::int32_t rowCount,
    std::uint32_t runLength,
    const std::int32_t* offsets,
    void* firstBuffer,
    void* secondBuffer,
    const std::int32_t* scaleValues,
    const std::int32_t* flags)
{
    if (rowCount <= 0)
        return;

    std::uint32_t rowStartBits = 0;
    std::int64_t rowPhysicalIndex = 0;
    std::uint64_t rowsRemaining = static_cast<std::uint32_t>(rowCount);
    do {
        const std::uint32_t rowEndBits = rowStartBits + runLength;
        if (signedBits(rowStartBits) < signedBits(rowEndBits)) {
            std::uint64_t remaining = runLength;
            std::int64_t physicalIndex = rowPhysicalIndex;
            do {
                if (flags[physicalIndex] != 0) {
                    const std::int32_t scaleValue = scaleValues[physicalIndex];
                    const PamScaledBlockBindings tables =
                        NativePamScaledBlockBindings(nullptr, nullptr);
                    const float factor = indexedScaleFactor(scaleValue, tables);
                    std::int32_t elementOffset;
                    std::int32_t elementCount;
                    const auto* const offsetBytes = reinterpret_cast<const unsigned char*>(offsets);
                    std::memcpy(&elementOffset, offsetBytes + physicalIndex * 4,
                                sizeof(elementOffset));
                    std::memcpy(&elementCount,
                                offsetBytes + (physicalIndex + kPackedCountOffset) * 4,
                                sizeof(elementCount));
                    (void)scaleFloatBufferSelectorZero(
                        offsetFloatBuffer(secondBuffer, elementOffset), factor,
                        offsetFloatBuffer(firstBuffer, elementOffset), elementCount);
                }
                ++physicalIndex;
            } while (--remaining != 0);
        }

        rowStartBits += static_cast<std::uint32_t>(rowStride);
        rowPhysicalIndex += rowStride;
    } while (--rowsRemaining != 0);
}

}  // namespace catb::aac::recovered
