#include "pam_work_preparation.h"

#include "analysis_primitives.h"
#include "pam_indexed_scaling.h"
#include "detail/portable_numeric.h"

#include <cstdint>
#include <cstring>
// #include <immintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {
namespace {

template <typename T>
T load(const void* base, std::int64_t offset) noexcept
{
    T value;
    const auto address = reinterpret_cast<std::uintptr_t>(base) +
                         static_cast<std::uintptr_t>(offset);
    std::memcpy(&value, reinterpret_cast<const void*>(address), sizeof(value));
    return value;
}

template <typename T>
void store(void* base, std::int64_t offset, T value) noexcept
{
    const auto address = reinterpret_cast<std::uintptr_t>(base) +
                         static_cast<std::uintptr_t>(offset);
    std::memcpy(reinterpret_cast<void*>(address), &value, sizeof(value));
}

std::int32_t signedBits(std::uint32_t bits) noexcept
{
    return bits <= 0x7fffffffu ? static_cast<std::int32_t>(bits)
                             : -1 - static_cast<std::int32_t>(~bits);
}

std::int32_t add32(std::int32_t left, std::int32_t right) noexcept
{
    return signedBits(static_cast<std::uint32_t>(left) + static_cast<std::uint32_t>(right));
}

std::int32_t sub32(std::int32_t left, std::int32_t right) noexcept
{
    return signedBits(static_cast<std::uint32_t>(left) - static_cast<std::uint32_t>(right));
}

std::int32_t mul32(std::int32_t left, std::int32_t right) noexcept
{
    return signedBits(static_cast<std::uint32_t>(left) * static_cast<std::uint32_t>(right));
}

std::int32_t word(const void* base, std::int64_t offset) noexcept
{
    return load<std::int32_t>(base, offset);
}

std::int64_t element(std::int64_t base, std::int32_t index) noexcept
{
    return base + static_cast<std::int64_t>(index) * 4;
}

float* floatPlane(void* work, std::int64_t offset) noexcept
{
    return reinterpret_cast<float*>(static_cast<unsigned char*>(work) + offset);
}

float add(float left, float right) noexcept
{
    return detail::AddFloat32(left, right);
}

float multiply(float left, float right) noexcept
{
    return detail::MultiplyFloat32(left, right);
}

float convert(std::int32_t value) noexcept
{
    return static_cast<float>(value);
}

const void* descriptor(const void* side, std::int64_t offset) noexcept
{
    const void* configuration = load<const void*>(side, 0);
    return load<const void*>(load<const void*>(configuration, offset), 0);
}

}  // namespace

std::uint64_t PreparePamWorkDescriptor(
    void* work, const void* info, std::uint8_t enableFlag, const void* channel,
    const void* side, std::uint64_t metadataPointer, std::int32_t blockType,
    std::uint64_t unusedArgument, std::uint8_t flag)
{
    (void)unusedArgument;
    store(work, 0x9d0, flag);
    store(work, 0x5b8, enableFlag);
    const void* infoDescriptor = load<const void*>(load<const void*>(info, 0x30), 0);
    store(work, 0x5c4, static_cast<std::uint32_t>(load<std::uint16_t>(infoDescriptor, 0)));
    store(work, 0x5c0, blockType);
    store(work, 0x5bc, word(channel, 0x23c));
    if (blockType >= 0 && blockType <= 3) {
        if (blockType == 2) {
            store(work, 0x5d4, word(load<const void*>(channel, 0x248), 0x64));
            for (std::int32_t row = 0; row < 8; ++row)
                store(work, element(0x5d8, row),
                      word(load<const void*>(channel, 0x248), element(0x44, row)));
        } else {
            store(work, 0x5d4, std::int32_t{1});
            store(work, 0x5d8, std::int32_t{1});
        }
    }

    std::int32_t type = word(work, 0x5c0);
    if (type >= 0 && type <= 3) {
        const void* table = descriptor(side, type == 2 ? 0x30 : 0x28);
        std::int32_t width = load<std::uint16_t>(table, 2);
        std::int32_t total = 0;
        store(work, 0x5cc, width);
        if (type == 2) {
            store(work, 0x5c8, mul32(word(work, 0x5d4), width));
            for (std::int32_t row = 0; row < word(work, 0x5d4); ++row) {
                std::int32_t rowBase = mul32(width, row);
                for (std::int32_t column = 0; column < width; ++column) {
                    const std::int32_t length = load<std::uint16_t>(table, 6 + static_cast<std::int64_t>(column) * 2);
                    store(work, element(0x5f8, add32(rowBase, column)),
                          mul32(length, word(work, element(0x5d8, row))));
                    store(work, element(0x7d8, add32(mul32(word(work, 0x5cc), row), column)), total);
                    width = word(work, 0x5cc);
                    rowBase = mul32(width, row);
                    total = add32(total, word(work, element(0x5f8, add32(rowBase, column))));
                }
            }
            store(work, element(0x7d8, word(work, 0x5c8)), total);
        } else {
            store(work, 0x5c8, width);
            for (std::int32_t band = 0; band < width; ++band) {
                store(work, element(0x7d8, band), total);
                store(work, element(0x5f8, band),
                      static_cast<std::int32_t>(load<std::uint16_t>(table, 6 + static_cast<std::int64_t>(band) * 2)));
                total = add32(total, load<std::uint16_t>(table, 6 + static_cast<std::int64_t>(band) * 2));
                width = word(work, 0x5c8);
            }
            store(work, element(0x7d8, width), total);
        }
    }

    type = word(work, 0x5c0);
    if (type == 0 || type == 1 || type == 3) {
        const std::size_t bytes = static_cast<std::size_t>(static_cast<std::int64_t>(word(work, 0x5c8)) * 4);
        std::memmove(static_cast<unsigned char*>(work) + 0x1f8,
                     static_cast<const unsigned char*>(side) + 0x1e8, bytes);
        std::memmove(static_cast<unsigned char*>(work) + 0x18,
                     static_cast<const unsigned char*>(side) + 8, bytes);
    } else if (type == 2) {
        std::int32_t width = word(work, 0x5cc);
        const void* frameInfo = load<const void*>(info, 8);
        const std::int32_t firstCount = sub32(width, word(frameInfo, 0x1b4));
        std::int32_t sourceRow = 0;
        for (std::int32_t row = 0; row < word(work, 0x5d4); ++row) {
            const std::int32_t copies = word(work, element(0x5d8, row));
            const float inverse = detail::DivideFloat32(1.0f, convert(copies));
            const auto& primitives = BackendZeroAnalysisWindowBindings();
            primitives.processRegion(floatPlane(work, element(0x1f8, mul32(width, row))), firstCount);
            primitives.processRegion(floatPlane(work, element(0x18, mul32(word(work, 0x5cc), row))), firstCount);
            std::int32_t column = 0;
            for (; column < firstCount; ++column) {
                for (std::int32_t copy = 0; copy < word(work, element(0x5d8, row)); ++copy) {
                    const std::int32_t sourceIndex = add32(mul32(add32(sourceRow, copy), 15), column);
                    std::int32_t destination = add32(mul32(word(work, 0x5cc), row), column);
                    store(work, element(0x1f8, destination),
                          add(load<float>(side, element(0x1e8, sourceIndex)),
                              load<float>(work, element(0x1f8, destination))));
                    destination = add32(mul32(word(work, 0x5cc), row), column);
                    store(work, element(0x18, destination),
                          add(load<float>(work, element(0x18, destination)),
                              load<float>(side, element(8, sourceIndex))));
                }
            }
            float* const firstValues = floatPlane(work, element(0x18, mul32(word(work, 0x5cc), row)));
            (void)ScalePamFloatBufferSelectorZero(firstValues, inverse, firstValues, firstCount);
            width = word(work, 0x5cc);
            for (; column < width; ++column) {
                const std::int32_t initialSource = add32(mul32(sourceRow, 15), column);
                float minimum = load<float>(side, element(0x1e8, initialSource));
                store(work, element(0x18, add32(mul32(width, row), column)),
                      load<float>(side, element(8, initialSource)));
                for (std::int32_t copy = 1; copy < word(work, element(0x5d8, row)); ++copy) {
                    const std::int32_t sourceIndex = add32(mul32(add32(sourceRow, copy), 15), column);
                    const float candidate = load<float>(side, element(0x1e8, sourceIndex));
                    // Native COMISS/JA keeps the newly read value on unordered.
                    if (!(candidate > minimum))
                        minimum = candidate;
                    const std::int32_t destination = add32(mul32(word(work, 0x5cc), row), column);
                    store(work, element(0x18, destination),
                          add(load<float>(work, element(0x18, destination)),
                              load<float>(side, element(8, sourceIndex))));
                }
                const std::int32_t destination = add32(mul32(word(work, 0x5cc), row), column);
                store(work, element(0x1f8, destination), multiply(minimum, convert(copies)));
                const std::int32_t output = add32(mul32(word(work, 0x5cc), row), column);
                store(work, element(0x18, output), multiply(inverse, load<float>(work, element(0x18, output))));
                width = word(work, 0x5cc);
            }
            sourceRow = add32(sourceRow, word(work, element(0x5d8, row)));
        }
    }
    for (std::int32_t i = 0; i < word(work, 0x5c8); ++i)
        store(work, element(0x9d4, i), std::uint32_t{0});
    store(work, 0xbc0, metadataPointer);
    store(work, 0xbb8, std::uint64_t{0});
    store(work, 0xbc8, std::uint64_t{0});
    return 0;
}

void ReorderPamGroupedSampleWords(
    const void* savedSamples, std::int32_t headerCount,
    const std::uint16_t* headerRunLengths, std::int32_t groupCount,
    const std::int32_t* repeatCounts, std::int32_t totalSamples,
    void* destination)
{
    std::uint32_t groupStarts[8];
    std::uint32_t prefix = 0;
    for (std::int32_t group = 0; group < groupCount; ++group) {
        groupStarts[group] = prefix;
        prefix += static_cast<std::uint32_t>(repeatCounts[group]);
    }
    const std::uint32_t stride = static_cast<std::uint32_t>(totalSamples / 8);
    std::uint32_t output = 0;
    for (std::int32_t group = 0; group < groupCount; ++group) {
        std::uint32_t sourceStart = groupStarts[group] * stride;
        const std::int32_t repeats = repeatCounts[group];
        for (std::int64_t band = 0; band < headerCount; ++band) {
            const std::uint32_t runLength = headerRunLengths[band];
            std::uint32_t source = sourceStart;
            for (std::int64_t copy = 0; copy < repeats; ++copy) {
                const auto destinationAddress = reinterpret_cast<std::uintptr_t>(destination) +
                    static_cast<std::uintptr_t>(static_cast<std::int64_t>(signedBits(output)) * 4);
                const auto sourceAddress = reinterpret_cast<std::uintptr_t>(savedSamples) +
                    static_cast<std::uintptr_t>(static_cast<std::int64_t>(signedBits(source)) * 4);
                std::memmove(reinterpret_cast<void*>(destinationAddress),
                             reinterpret_cast<const void*>(sourceAddress),
                             static_cast<std::size_t>(runLength) * 4);
                output += runLength;
                source += stride;
            }
            sourceStart += runLength;
        }
    }
    const std::int32_t written = signedBits(output);
    if (written < totalSamples) {
        const std::int64_t remaining = sub32(totalSamples, written);
        for (std::int64_t index = 0; index < remaining; ++index)
            store(destination, (static_cast<std::int64_t>(written) + index) * 4,
                  std::uint32_t{0});
    }
}

std::int32_t TrimPamZeroTailBands(
    std::int32_t columnCount, std::uint32_t rowCount,
    const std::int32_t* sampleCounts, const std::int32_t* sampleOffsets,
    const float* samples) noexcept
{
    const std::int64_t stride = columnCount;
    while (columnCount > 0) {
        bool allZero = true;
        if (signedBits(rowCount) > 0) {
            std::int64_t physical = static_cast<std::int64_t>(columnCount) - 1;
            for (std::uint64_t row = 0; row < rowCount; ++row) {
                const std::int32_t count = sampleCounts[physical];
                if (count > 0) {
                    const float* const band = samples + sampleOffsets[physical];
                    for (std::int64_t index = 0; index < count; ++index) {
                        if (band[index] != 0.0f) {
                            allZero = false;
                            break;
                        }
                    }
                }
                physical += stride;
            }
        }
        if (!allZero)
            return columnCount;
        --columnCount;
    }
    return columnCount;
}

std::int32_t FinalizePamWorkDescriptor(
    void* work, const std::uint16_t* shortDescriptor)
{
    if (word(work, 0x5c0) == 2) {
        alignas(16) std::uint32_t savedSamples[1024];
        std::memmove(savedSamples, load<const void*>(work, 0),
                     static_cast<std::size_t>(static_cast<std::int64_t>(word(work, 0x5c4)) * 4));
        ReorderPamGroupedSampleWords(
            savedSamples, shortDescriptor[1], shortDescriptor + 3,
            word(work, 0x5d4),
            reinterpret_cast<const std::int32_t*>(static_cast<const unsigned char*>(work) + 0x5d8),
            0x400, load<void*>(work, 0));
    }
    const std::int32_t columns = TrimPamZeroTailBands(
        word(work, 0x5cc), static_cast<std::uint32_t>(word(work, 0x5d4)),
        reinterpret_cast<const std::int32_t*>(static_cast<const unsigned char*>(work) + 0x5f8),
        reinterpret_cast<const std::int32_t*>(static_cast<const unsigned char*>(work) + 0x7d8),
        load<const float*>(work, 0));
    store(work, 0x5d0, columns);
    return columns;
}

void FinalizePamCommonWindowWorkPair(void* firstWork, void* secondWork) noexcept
{
    store(firstWork, 0x5b8, std::uint8_t{1});
    store(secondWork, 0x5b8, std::uint8_t{1});
    std::int32_t columns = word(secondWork, 0x5d0);
    const std::int32_t firstColumns = word(firstWork, 0x5d0);
    if (columns < firstColumns)
        columns = firstColumns;
    store(firstWork, 0x5d0, columns);
    store(secondWork, 0x5d0, columns);
}

}  // namespace catb::aac::recovered
