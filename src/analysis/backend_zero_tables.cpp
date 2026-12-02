#include "backend_zero_tables.h"

#include "detail/portable_numeric.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
// #include <xmmintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(void*) == 8, "recovered backend zero tables require x64");
static_assert(sizeof(std::int32_t) == 4);
static_assert(sizeof(float) == 4);

std::int32_t signedFromBits(const std::uint32_t bits)
{
    return static_cast<std::int32_t>(bits <= 0x7FFFFFFFu
        ? static_cast<std::int64_t>(bits)
        : static_cast<std::int64_t>(bits) - 0x100000000LL);
}

std::int32_t add32(const std::int32_t left, const std::int32_t right)
{
    return signedFromBits(static_cast<std::uint32_t>(left) +
                          static_cast<std::uint32_t>(right));
}

std::int32_t sub32(const std::int32_t left, const std::int32_t right)
{
    return signedFromBits(static_cast<std::uint32_t>(left) -
                          static_cast<std::uint32_t>(right));
}

std::int32_t mul32(const std::int32_t left, const std::int32_t right)
{
    return signedFromBits(static_cast<std::uint32_t>(left) *
                          static_cast<std::uint32_t>(right));
}

std::int32_t arithmeticShiftRight(const std::int32_t value,
                                  const unsigned int count)
{
    if (value >= 0)
        return value / static_cast<std::int32_t>(1u << count);
    const std::int64_t divisor = static_cast<std::int64_t>(1u << count);
    return static_cast<std::int32_t>(-
        ((-static_cast<std::int64_t>(value) + divisor - 1) / divisor));
}

std::int32_t signedByteValue(const std::int32_t value)
{
    const std::uint8_t lowByte = static_cast<std::uint8_t>(
        static_cast<std::uint32_t>(value));
    return lowByte <= 0x7Fu
        ? static_cast<std::int32_t>(lowByte)
        : static_cast<std::int32_t>(lowByte) - 0x100;
}

void storeWord(void* const base, const std::int64_t index,
               const std::uint32_t value)
{
    const auto byteOffset = static_cast<std::ptrdiff_t>(index * 4);
    std::memcpy(static_cast<std::uint8_t*>(base) + byteOffset,
                &value, sizeof(value));
}

std::uint32_t loadSeedWord(const float* const seed, const std::int64_t index)
{
    std::uint32_t value;
    const auto byteOffset = static_cast<std::ptrdiff_t>(index * 4);
    std::memcpy(&value,
                reinterpret_cast<const std::uint8_t*>(seed) + byteOffset,
                sizeof(value));
    return value;
}

float loadSeedFloat(const float* const seed, const std::int64_t index)
{
    float value;
    const auto byteOffset = static_cast<std::ptrdiff_t>(index * 4);
    std::memcpy(&value,
                reinterpret_cast<const std::uint8_t*>(seed) + byteOffset,
                sizeof(value));
    return value;
}

float subtractFromPositiveZero(const float value)
{
    /* Retained SUBSS operation, with positive zero as the first operand. */
    return detail::SubtractFloat32(0.0f, value);
}

std::uint32_t floatBits(const float value)
{
    std::uint32_t bits;
    std::memcpy(&bits, &value, sizeof(bits));
    return bits;
}

void* alignedAddressAfter(void* const base, const std::int64_t byteOffset)
{
    const std::uintptr_t endAddress =
        reinterpret_cast<std::uintptr_t>(base) +
        static_cast<std::uintptr_t>(byteOffset);
    const std::uintptr_t alignment =
        (std::uintptr_t{0} - (endAddress & 0x3Fu)) & 0x3Fu;
    return reinterpret_cast<void*>(endAddress + alignment);
}

std::int32_t quarterWithUnsignedCorrection(const std::int32_t value)
{
    const std::int32_t half = arithmeticShiftRight(value, 1);
    const std::uint32_t correction =
        static_cast<std::uint32_t>(half) >> 30;
    const std::int32_t adjusted = signedFromBits(
        correction + static_cast<std::uint32_t>(value));
    return arithmeticShiftRight(adjusted, 2);
}

}  // namespace

void* BuildBackendZeroPermutationTable(
    const std::int32_t exponent, void* const permutationStorage) noexcept
{
    if (exponent < 2)
        return permutationStorage;

    const std::int32_t signedLowByte = signedByteValue(exponent);
    const std::uint32_t shift =
        (static_cast<std::uint32_t>(signedLowByte) + 0x1Eu) & 0x1Fu;
    const std::int32_t tableLength = signedFromBits(1u << shift);
    const std::int64_t tableLength64 = tableLength;
    const std::int32_t halfLength = arithmeticShiftRight(tableLength, 1);
    std::int32_t reversal = 0;
    std::int64_t lowPosition = 0;
    std::int64_t highPosition = tableLength64 - 1;
    std::int32_t index = 1;

    if (tableLength > 1) {
        do {
            std::int32_t reverseBit = halfLength;
            if (halfLength <= reversal) {
                do {
                    reversal = sub32(reversal, reverseBit);
                    reverseBit = arithmeticShiftRight(reverseBit, 1);
                } while (reverseBit <= reversal);
            }
            reversal = add32(reversal, reverseBit);

            if (index < reversal) {
                storeWord(permutationStorage, lowPosition,
                          static_cast<std::uint32_t>(mul32(index, 4)));
                storeWord(permutationStorage, lowPosition + 1,
                          static_cast<std::uint32_t>(mul32(reversal, 4)));
                lowPosition += 2;
            } else if (index == reversal) {
                storeWord(permutationStorage, highPosition,
                          static_cast<std::uint32_t>(mul32(index, 4)));
                --highPosition;
            }

            index = add32(index, 1);
        } while (index < tableLength);
    }

    storeWord(permutationStorage, lowPosition, 0);
    storeWord(permutationStorage, tableLength64, 0);

    const std::int64_t endOffset = tableLength64 * 4 + 4;
    return alignedAddressAfter(permutationStorage, endOffset);
}

void* BuildBackendZeroStageTable(
    const std::uint8_t exponent, const float* const seed,
    const std::int8_t seedExponent, void* const destinationStorage) noexcept
{
    const std::uint32_t countBits = 1u << (exponent & 0x1Fu);
    const std::int32_t transformLength = signedFromBits(countBits);
    const std::uint32_t correction =
        static_cast<std::uint32_t>(
            arithmeticShiftRight(transformLength, 1)) >> 30;
    const std::int32_t lastIteration = arithmeticShiftRight(
        signedFromBits(correction + countBits), 2);

    if (lastIteration >= 0) {
        const std::int32_t exponentDifference =
            static_cast<std::int32_t>(seedExponent) -
            static_cast<std::int32_t>(exponent);
        const std::uint32_t scaleShift =
            static_cast<std::uint32_t>(exponentDifference) & 0x1Fu;
        const std::int32_t scale = signedFromBits(1u << scaleShift);
        const std::int32_t halfLength = transformLength / 2;
        const std::int32_t initialOffset = mul32(halfLength, scale);
        const std::int32_t iterationOffset = mul32(scale, lastIteration);

        std::int32_t outputWordIndex = 0;
        std::int32_t coefficientPairIndex = 0;
        std::int64_t offsetA = initialOffset;
        std::int64_t offsetB = -static_cast<std::int64_t>(iterationOffset);
        std::int64_t offsetC = iterationOffset;
        std::int32_t offsetD = 0;
        std::int64_t offsetE = iterationOffset;
        std::int64_t offsetF = iterationOffset;
        std::int32_t localOffset = 0;
        std::int32_t iteration = 0;
        std::int64_t offsetG = 0;
        std::int64_t offsetH = 0;
        std::int64_t offsetI = 0;

        do {
            const std::int64_t destinationByteOffset =
                static_cast<std::int64_t>(outputWordIndex) * 8;

            storeWord(destinationStorage, destinationByteOffset / 4,
                      loadSeedWord(seed, offsetF));

            const float negativeAtSeedLVar9 =
                subtractFromPositiveZero(loadSeedFloat(seed, offsetG));
            storeWord(destinationStorage,
                      (destinationByteOffset + 4) / 4,
                      floatBits(negativeAtSeedLVar9));

            if (lastIteration < coefficientPairIndex) {
                const float negativeAtB =
                    subtractFromPositiveZero(loadSeedFloat(seed, offsetB));
                storeWord(destinationStorage,
                          (destinationByteOffset + 8) / 4,
                          floatBits(negativeAtB));

                const float negativeAtA =
                    subtractFromPositiveZero(loadSeedFloat(seed, offsetA));
                storeWord(destinationStorage,
                          (destinationByteOffset + 12) / 4,
                          floatBits(negativeAtA));
            } else {
                storeWord(destinationStorage,
                          (destinationByteOffset + 8) / 4,
                          loadSeedWord(seed, offsetC));

                const float negativeAtLocal58 =
                    subtractFromPositiveZero(loadSeedFloat(seed, offsetI));
                storeWord(destinationStorage,
                          (destinationByteOffset + 12) / 4,
                          floatBits(negativeAtLocal58));
            }

            std::uint32_t finalWord = 0;
            if (lastIteration < outputWordIndex) {
                if (halfLength < outputWordIndex) {
                    const std::int32_t tripleLength = mul32(transformLength, 3);
                    const std::int32_t coefficientScale =
                        quarterWithUnsignedCorrection(tripleLength);
                    const std::int32_t coefficientIndex = add32(
                        mul32(coefficientScale, scale), offsetD);
                    const float negativeAtIndex = subtractFromPositiveZero(
                        loadSeedFloat(seed, coefficientIndex));
                    storeWord(destinationStorage,
                              (destinationByteOffset + 16) / 4,
                              floatBits(negativeAtIndex));
                    finalWord = loadSeedWord(
                        seed, sub32(localOffset, initialOffset));
                } else {
                    const float negativeAtIndex = subtractFromPositiveZero(
                        loadSeedFloat(seed,
                                      sub32(localOffset, iterationOffset)));
                    storeWord(destinationStorage,
                              (destinationByteOffset + 16) / 4,
                              floatBits(negativeAtIndex));
                    const float negativeAtSecond = subtractFromPositiveZero(
                        loadSeedFloat(seed, add32(initialOffset, offsetD)));
                    finalWord = floatBits(negativeAtSecond);
                }
            } else {
                storeWord(destinationStorage,
                          (destinationByteOffset + 16) / 4,
                          loadSeedWord(seed, offsetE));
                const float negativeAtH =
                    subtractFromPositiveZero(loadSeedFloat(seed, offsetH));
                finalWord = floatBits(negativeAtH);
            }

            storeWord(destinationStorage,
                      (destinationByteOffset + 20) / 4, finalWord);

            outputWordIndex = add32(outputWordIndex, 3);
            coefficientPairIndex = add32(coefficientPairIndex, 2);
            offsetC += mul32(scale, -2);
            offsetA += mul32(scale, -2);
            offsetB += mul32(scale, 2);
            iteration = add32(iteration, 1);
            localOffset = add32(localOffset, mul32(scale, 3));
            offsetF += signedFromBits(
                0u - static_cast<std::uint32_t>(scale));
            offsetG += scale;
            offsetI += mul32(scale, 2);
            offsetE += mul32(scale, -3);
            offsetD = add32(offsetD, mul32(scale, -3));
            offsetH += mul32(scale, 3);
        } while (static_cast<std::uint32_t>(iteration) <
                 static_cast<std::uint32_t>(lastIteration) + 1u);
    }

    const std::int32_t recordSpan = mul32(lastIteration, 3);
    const std::int64_t endOffset =
        static_cast<std::int64_t>(recordSpan) * 8 + 0x18;
    return alignedAddressAfter(destinationStorage, endOffset);
}

}  // namespace catb::aac::recovered
