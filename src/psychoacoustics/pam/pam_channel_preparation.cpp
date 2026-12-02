#include "pam_channel_preparation.h"

#include "pam_quantization.h"
#include "pam_records.h"
#include "pam_special_values.h"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include "detail/portable_numeric.h"
// #include <emmintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {
namespace {

template <typename T>
T readField(const void* base, const std::size_t offset)
{
    T value;
    std::memcpy(&value, static_cast<const std::uint8_t*>(base) + offset,
                sizeof(value));
    return value;
}

template <typename T>
void writeField(void* base, const std::size_t offset, const T value)
{
    std::memcpy(static_cast<std::uint8_t*>(base) + offset, &value,
                sizeof(value));
}

float floatFromBits(const std::uint32_t bits) noexcept
{
    float value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

double finiteSqrt(const double value)
{
    return detail::SquareRootFloat64(value);
}

std::uint32_t buildFiniteBandPeakIndex(
    const float* const magnitudes, const std::int32_t count)
{
    float maximum = magnitudes[0];
    std::uint32_t maximumIndex = 0;
    for (std::int32_t index = 1; index < count; ++index) {
        const float value = magnitudes[index];
        if (maximum < value) {
            maximum = value;
            maximumIndex = static_cast<std::uint32_t>(index);
        }
    }
    return maximumIndex;
}

float selectedProductMaximum(
    const PamBandRecord* const records, const std::int32_t count)
{
    const PamBandRecord& first = records[0];
    float maximum = first.productValues[first.field08];
    for (std::int32_t index = 1; index < count; ++index) {
        const PamBandRecord& record = records[index];
        const float value = record.productValues[record.field08];
        if (maximum < value)
            maximum = value;
    }
    return maximum;
}

void prepareEncodingView(
    void* const channel, const void* const work,
    const std::int32_t activeBandCount,
    const std::int32_t clearCount,
    const ScalarLogErrorHandler logErrorHandler)
{
    auto* const channelBytes = static_cast<std::uint8_t*>(channel);
    const auto* const workBytes = static_cast<const std::uint8_t*>(work);
    auto* const encoding = channelBytes + 0x6088;
    const auto* const records = reinterpret_cast<const PamBandRecord*>(
        channelBytes + 0x4420);

    writeField(encoding, 0x00, readField<std::uint32_t>(channel, 0x56e4));
    writeField(encoding, 0x04, readField<std::uint32_t>(channel, 0x56e8));

    const void* const specialPayloadRecord =
        readField<const void*>(work, 0xbc8);
    CopyPamSpecialTablesFromPayloadRecord(
        readField<std::int32_t>(channel, 0x56e8), specialPayloadRecord,
        encoding);

    std::memset(encoding + 0x08, 0, 0x1e0);
    std::memset(encoding + 0x3d8, 0, 0x1e0);
    std::memset(encoding + 0x1e8, 0, 0x1e0);

    const float maximumProduct =
        selectedProductMaximum(records, activeBandCount);
    std::int32_t initialScale = 0;
    if (0.0f < maximumProduct) {
        const float logarithm =
            ComputeScalarLogarithmSse(maximumProduct, logErrorHandler);
        const float scaled = detail::SubtractFloat32(
            detail::MultiplyFloat32(logarithm, floatFromBits(0x40f6384fu)),
            floatFromBits(0x428aaa30u));
        initialScale = static_cast<std::int32_t>(
            std::ceil(static_cast<double>(scaled)));
    }

    if (initialScale < -99)
        initialScale = -100;
    const std::int32_t clampedScale = initialScale < 155 ? initialScale : 155;
    writeField(encoding, 0x3c8, clampedScale);

    std::memset(channel, 0,
                static_cast<std::size_t>(clearCount) * sizeof(std::uint32_t));
    writeField(channel, 0x6068, workBytes + 0x9d4);
    writeField(channel, 0x6070, readField<const void*>(work, 0xbb8));
    writeField(channel, 0x6078, readField<const void*>(work, 0xbc0));
}

}  // namespace

void InitializePamChannel(
    void* const channel, void* const work, const std::int32_t valueCount,
    const std::uint32_t modeWord,
    const ScalarLogErrorHandler logErrorHandler,
    const std::int32_t auxiliarySelector)
{
    auto* const channelBytes = static_cast<std::uint8_t*>(channel);
    const auto* const workBytes = static_cast<const std::uint8_t*>(work);

    const std::int32_t rowCount = readField<std::int32_t>(work, 0x5d4);
    const std::int32_t mode = readField<std::int32_t>(work, 0x5c0);
    writeField(channel, 0x56e8, mode);
    writeField(channel, 0x56f0, rowCount);
    for (std::int32_t row = 0; row < rowCount; ++row) {
        writeField(channel, 0x4400 + static_cast<std::size_t>(row) * 4,
                   readField<std::uint32_t>(work,
                       0x5d8 + static_cast<std::size_t>(row) * 4));
    }

    writeField(channel, 0x56ec, readField<std::uint32_t>(work, 0x5bc));
    writeField(channel, 0x605c, readField<std::int32_t>(work, 0x5c8));
    writeField(channel, 0x6060, readField<std::int32_t>(work, 0x5cc));
    writeField(channel, 0x6064, readField<std::int32_t>(work, 0x5d0));
    writeField(channel, 0x6080, readField<std::uint8_t>(work, 0x5b8));
    writeField(channel, 0x56e0, std::uint8_t{0});

    const std::int32_t rowStride = readField<std::int32_t>(work, 0x5cc);
    const std::int32_t flagColumnCount = readField<std::int32_t>(work, 0x5d0);
    const auto* const flagRows = workBytes + 0x9d4;
    for (std::int32_t row = 0; row < rowCount; ++row) {
        if (flagColumnCount <= 0)
            continue;
        const std::size_t rowOffset =
            static_cast<std::size_t>(rowStride) *
            static_cast<std::size_t>(row) * sizeof(std::uint32_t);
        for (std::int32_t column = 0; column < flagColumnCount; ++column) {
            if ((flagRows[rowOffset + static_cast<std::size_t>(column) * 4] &
                 0x20u) != 0) {
                writeField(channel, 0x56e0, std::uint8_t{1});
                row = rowCount;
                break;
            }
        }
    }

    const float* const source = readField<const float*>(work, 0x00);
    float* const magnitudes = reinterpret_cast<float*>(channelBytes + 0x1000);
    auto* const signs = channelBytes + 0x2000;
    float* const products = reinterpret_cast<float*>(channelBytes + 0x2400);
    const PamMagnitudeSignBindings magnitudeBindings =
        NativePamMagnitudeSignBindings(&finiteSqrt);

    // 408EC0 selects 41A460 only for mode 20/40; its positive auxiliary
    // branch is 41A690. Other modes retain scalar 41A590 independently.
    const bool nativeDispatcherMode =
        ((modeWord - 0x20u) & 0xffffffdfu) == 0u;
    const std::int32_t magnitudeCount = nativeDispatcherMode && auxiliarySelector > 0
        ? BuildPamMagnitudeSignProductsPacked(
              source, magnitudes, signs, products, valueCount)
        : BuildPamMagnitudeSignProducts(
              source, magnitudes, signs, products, valueCount, magnitudeBindings);
    writeField(channel, 0x6054, magnitudeCount);

    const std::int32_t activeBandLimit =
        readField<std::int32_t>(channel, 0x605c);
    const std::int32_t clearCount = readField<std::int32_t>(work, 0x5c4);
    const auto* const bandSampleCounts =
        reinterpret_cast<const std::int32_t*>(workBytes + 0x5f8);
    const auto* const bandField24Values =
        reinterpret_cast<const float*>(workBytes + 0x18);
    const auto* const bandDenominators =
        reinterpret_cast<const float*>(workBytes + 0x1f8);
    auto* const records = reinterpret_cast<PamBandRecord*>(channelBytes + 0x4420);
    auto* const offsets = reinterpret_cast<PamBandOffsetTables*>(channelBytes + 0x56f4);
    const PamBandRecordBindings recordBindings{
        floatFromBits(0x3f800000u), &buildFiniteBandPeakIndex};
    const std::int32_t activeBandCount = BuildPamBandRecords(
        magnitudes, products, activeBandLimit, bandSampleCounts,
        bandField24Values, bandDenominators, magnitudeCount, records, offsets,
        recordBindings);
    writeField(channel, 0x6058, activeBandCount);

    prepareEncodingView(channel, work, activeBandCount, clearCount,
                        logErrorHandler);
}

}  // namespace catb::aac::recovered
