#include "pam_records.h"

#include <cstdint>
#include <cstring>
#include "detail/portable_numeric.h"
// #include <xmmintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {
namespace {

std::int32_t signedFromBits(const std::uint32_t bits) noexcept
{
    const std::int64_t value = static_cast<std::int64_t>(bits);
    return static_cast<std::int32_t>(bits <= 0x7FFFFFFFu
        ? value : value - 0x100000000LL);
}

float divideScalar(const float numerator, const float denominator) noexcept
{
    return detail::DivideFloat32(numerator, denominator);
}

std::uint32_t floatBits(const float value) noexcept
{
    std::uint32_t bits;
    std::memcpy(&bits, &value, sizeof(bits));
    return bits;
}

template <typename T>
const T* signedIndexAddress(const T* const base, const std::int32_t index) noexcept
{
    const std::int64_t byteOffset = static_cast<std::int64_t>(index) * 4;
    const std::uintptr_t address = reinterpret_cast<std::uintptr_t>(base) +
        static_cast<std::uintptr_t>(byteOffset);
    return reinterpret_cast<const T*>(address);
}

std::int32_t signedByte(const std::uint8_t value) noexcept
{
    return value < 0x80u
        ? static_cast<std::int32_t>(value)
        : static_cast<std::int32_t>(value) - 0x100;
}

std::int32_t multiplyLow32(
    const std::int32_t multiplier, const std::int32_t value) noexcept
{
    const std::uint32_t product = static_cast<std::uint32_t>(multiplier) *
                                  static_cast<std::uint32_t>(value);
    return signedFromBits(product);
}

}  // namespace

std::int32_t BuildPamBandRecords(
    const float* const magnitudeValues,
    const float* const productValues,
    const std::int32_t activeBandLimit,
    const std::int32_t* const bandSampleCounts,
    const void* const bandField24Values,
    const float* const bandDenominators,
    const std::int32_t sampleLimit,
    PamBandRecord* const records,
    PamBandOffsetTables* const offsets,
    const PamBandRecordBindings& bindings) noexcept
{
    std::int32_t activeBands = 0;
    std::uint32_t nextSampleStartBits = 0;

    if (activeBandLimit > 0) {
        do {
            const std::int32_t sampleStart = signedFromBits(nextSampleStartBits);
            if (sampleStart >= sampleLimit)
                break;

            const float divisorForFactor = bandDenominators[activeBands];
            const float scaleFactor = floatBits(divisorForFactor) == 0
                ? 0.0f
                : divideScalar(bindings.scaleFactorNumerator, divisorForFactor);

            const std::int32_t bandSampleCount = bandSampleCounts[activeBands];
            std::uint32_t field24;
            std::memcpy(&field24, static_cast<const unsigned char*>(bandField24Values) +
                        static_cast<std::size_t>(activeBands) * sizeof(field24), sizeof(field24));
            PamBandRecord& record = records[activeBands];
            record.magnitudeValues = signedIndexAddress(magnitudeValues, sampleStart);
            record.productValues = signedIndexAddress(productValues, sampleStart);
            record.field24 = field24;
            offsets->sampleCounts[activeBands] = bandSampleCount;
            record.sampleCount = bandSampleCount;
            offsets->sampleStarts[activeBands] = nextSampleStartBits;
            record.sampleStart = sampleStart;

            offsets->denominators[activeBands] = bandDenominators[activeBands];
            record.field0c = bandDenominators[activeBands];

            const std::uint32_t field08 = bindings.buildField08(
                record.magnitudeValues, record.sampleCount);
            record.field08 = field08;
            const std::int32_t currentBand = activeBands;
            ++activeBands;

            nextSampleStartBits += static_cast<std::uint32_t>(
                bandSampleCounts[currentBand]);
            offsets->scaleFactors[currentBand] = scaleFactor;
            offsets->field08Values[currentBand] = field08;
            records[currentBand].scaleFactor = scaleFactor;
        } while (activeBands < activeBandLimit);
    }

    for (std::int32_t index = activeBands;
         index < static_cast<std::int32_t>(kPamBandRecordCapacity);
         ++index) {
        const std::int32_t sampleStart = signedFromBits(nextSampleStartBits);
        const std::int32_t sampleCount = bandSampleCounts[index];
        PamBandRecord& record = records[index];
        record.sampleStart = sampleStart;
        record.sampleCount = sampleCount;
        record.field08 = 0;
        record.field0c = 0.0f;
        record.magnitudeValues = signedIndexAddress(magnitudeValues, sampleStart);
        record.productValues = signedIndexAddress(productValues, sampleStart);
        record.scaleFactor = 0.0f;
        record.field24 = 0;

        nextSampleStartBits += static_cast<std::uint32_t>(sampleCount);
    }

    return activeBands;
}

void ApplyPamSignMultipliers(
    const std::uint8_t* const signFactors,
    const std::int32_t* const scaledValues,
    std::int32_t* const samples,
    const std::uint32_t count) noexcept
{
    const std::uint32_t alignedCount = count & 0xFFFFFFFCu;
    std::uint32_t index = 0;

    if (alignedCount != 0 && alignedCount < 0x80000000u) {
        do {
            const std::int32_t value0 = scaledValues[index];
            const std::int32_t value1 = scaledValues[index + 1];
            const std::int32_t value2 = scaledValues[index + 2];
            const std::int32_t value3 = scaledValues[index + 3];
            const std::int32_t factor0 = signedByte(signFactors[index]);
            const std::int32_t factor1 = signedByte(signFactors[index + 1]);
            const std::int32_t factor2 = signedByte(signFactors[index + 2]);
            const std::int32_t factor3 = signedByte(signFactors[index + 3]);

            samples[index] = multiplyLow32(factor0, value0);
            samples[index + 1] = multiplyLow32(factor1, value1);
            samples[index + 2] = multiplyLow32(factor2, value2);
            samples[index + 3] = multiplyLow32(factor3, value3);
            index += 4;
        } while (index < alignedCount);
    }

    const std::int32_t signedCount = signedFromBits(count);
    if (static_cast<std::int32_t>(index) < signedCount) {
        for (std::int32_t tail = static_cast<std::int32_t>(index);
             tail < signedCount; ++tail) {
            const std::int32_t factor = signedByte(signFactors[tail]);
            const std::int32_t value = scaledValues[tail];
            samples[tail] = multiplyLow32(factor, value);
        }
    }
}

}  // namespace catb::aac::recovered
