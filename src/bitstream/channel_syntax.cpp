#include "channel_syntax.h"

#include "bit_writer.h"
#include "native_tables.h"

#include <cstddef>
#include <cstdint>
#include <cstring>

namespace catb::aac::recovered {
namespace {

std::int32_t ReadInt32(const unsigned char* bytes, const std::ptrdiff_t offset)
{
    std::int32_t value;
    std::memcpy(&value, bytes + offset, sizeof(value));
    return value;
}

std::int32_t WrappedAdd(const std::int32_t left, const std::int32_t right)
{
    const std::uint32_t bits = static_cast<std::uint32_t>(left) +
                               static_cast<std::uint32_t>(right);
    std::int32_t result;
    std::memcpy(&result, &bits, sizeof(result));
    return result;
}

std::int32_t WrappedSubtract(const std::int32_t left, const std::int32_t right)
{
    const std::uint32_t bits = static_cast<std::uint32_t>(left) -
                               static_cast<std::uint32_t>(right);
    std::int32_t result;
    std::memcpy(&result, &bits, sizeof(result));
    return result;
}

std::uint32_t ReadDeltaCodeword(
    const unsigned short* const tableAtZero,
    const std::int32_t delta)
{
    const std::ptrdiff_t halfwordIndex = static_cast<std::ptrdiff_t>(delta) * 2;
    const std::uint32_t low = tableAtZero[halfwordIndex];
    const std::uint32_t high = tableAtZero[halfwordIndex + 1];
    return low | (high << 16);
}

void WriteDeltaCode(
    void* const bitStream,
    const std::int32_t delta,
    const ScaleFactorDeltaTableBindings& tables)
{
    const std::ptrdiff_t index = static_cast<std::ptrdiff_t>(delta);
    const std::uint32_t codeword = ReadDeltaCodeword(
        tables.codewordHalfwordsAtDeltaZero, delta);
    const int bitLength = tables.bitLengthsAtDeltaZero[index];
    WritePackedBitsWithFeedback(bitStream, codeword, bitLength);
}

}  // namespace

ScaleFactorDeltaTableBindings NativeScaleFactorDeltaCodewordBindings(
    const int* const bitLengthsAtDeltaZero) noexcept
{
    const unsigned short* const capturedWindow = NativeSpectralCodeTables().escapeCodes;
    return {
        capturedWindow + ((0x18063EED0u - 0x18063EB90u) / sizeof(unsigned short)),
        bitLengthsAtDeltaZero,
    };
}

void WriteScaleFactorDeltaCode(
    const int delta, void* const bitStream,
    const ScaleFactorDeltaTableBindings& tables)
{
    WriteDeltaCode(bitStream, delta, tables);
}

void WriteWindowInformation(
    const void* const channelState,
    const void* const windowCodingInfo,
    void* const bitStream)
{
    const auto* const channelBytes = static_cast<const unsigned char*>(channelState);
    const auto* const codingBytes = static_cast<const unsigned char*>(windowCodingInfo);

    WritePackedBitsWithFeedback(bitStream, 0u, 1);
    WritePackedBitsWithFeedback(bitStream,
        static_cast<unsigned>(ReadInt32(channelBytes, 0x56E8)), 2);
    WritePackedBitsWithFeedback(bitStream,
        static_cast<unsigned>(ReadInt32(channelBytes, 0x56EC)), 1);

    const std::int32_t sequence = ReadInt32(channelBytes, 0x56E8);
    if (sequence < 0)
        return;

    if (sequence > 1) {
        if (sequence == 2) {
            WritePackedBitsWithFeedback(bitStream,
                static_cast<unsigned>(ReadInt32(codingBytes, 8)), 4);

            const std::int32_t groupCount = ReadInt32(channelBytes, 0x56F0);
            std::uint32_t grouping = 0;
            const auto* const groupLengths = channelBytes + 0x4400;
            if (groupCount > 0) {
                std::int32_t group = 0;
                do {
                    const std::int32_t length = ReadInt32(
                        groupLengths, static_cast<std::ptrdiff_t>(group) * 4);
                    grouping *= 2u;
                    if (length > 1) {
                        std::int32_t repeat = length - 1;
                        do {
                            grouping = grouping * 2u | 1u;
                            --repeat;
                        } while (repeat != 0);
                    }
                    ++group;
                } while (group < groupCount);
            }
            WritePackedBitsWithFeedback(bitStream, grouping, 7);
            return;
        }
        if (sequence != 3)
            return;
    }

    WritePackedBitsWithFeedback(bitStream,
        static_cast<unsigned>(ReadInt32(codingBytes, 8)), 6);
    WritePackedBitsWithFeedback(bitStream, 0u, 1);
}

void WriteSectionData(const void* const sectionTable, void* const bitStream)
{
    const auto* const tableBytes = static_cast<const unsigned char*>(sectionTable);
    const std::int32_t sequence = ReadInt32(tableBytes, 0);
    std::uint32_t escapeLength = 0;
    int escapeLengthBits = 0;
    if (sequence >= 0) {
        if (sequence > 1) {
            if (sequence == 2) {
                escapeLength = 7;
                escapeLengthBits = 3;
            } else if (sequence == 3) {
                escapeLength = 31;
                escapeLengthBits = 5;
            }
        } else {
            escapeLength = 31;
            escapeLengthBits = 5;
        }
    }

    std::int32_t group = 0;
    const unsigned char* entry = tableBytes + 0x1C;
    if (ReadInt32(tableBytes, 0x10) > 0) {
        do {
            WritePackedBitsWithFeedback(bitStream,
                static_cast<unsigned>(ReadInt32(entry, -8)), 4);
            std::int32_t sectionLength = ReadInt32(entry, 0);
            while (sectionLength >= static_cast<std::int32_t>(escapeLength)) {
                WritePackedBitsWithFeedback(bitStream, escapeLength, escapeLengthBits);
                sectionLength -= static_cast<std::int32_t>(escapeLength);
            }
            WritePackedBitsWithFeedback(bitStream,
                static_cast<unsigned>(sectionLength), escapeLengthBits);

            group = WrappedAdd(group, 1);
            entry += 0x44;
        } while (group < ReadInt32(tableBytes, 0x10));
    }
}

void WriteScaleFactorDeltas(
    const void* const groupTable,
    const void* const channelState,
    void* const bitStream,
    const ScaleFactorDeltaTableBindings& tables)
{
    const auto* const groupBytes = static_cast<const unsigned char*>(groupTable);
    const auto* const channelBytes = static_cast<const unsigned char*>(channelState);

    std::int32_t ordinaryPrevious = 0;
    std::int32_t specialPrevious = 0;
    std::int32_t group = 0;
    const unsigned char* entry = groupBytes + 0x1C;
    if (ReadInt32(groupBytes, 0x10) <= 0)
        return;

    do {
        const std::int32_t tag = ReadInt32(entry, -8);
        if (tag == 14 || tag == 15) {
            std::int32_t index = ReadInt32(entry, -4);
            const std::int32_t initialEnd = WrappedAdd(index, ReadInt32(entry, 0));
            if (index < initialEnd) {
                const unsigned char* value = channelBytes + 0x5BC +
                    static_cast<std::ptrdiff_t>(index) * 4;
                do {
                    const std::int32_t currentForDelta = ReadInt32(value, 0);
                    const std::int32_t delta = WrappedSubtract(currentForDelta, specialPrevious);
                    specialPrevious = ReadInt32(value, 0);
                    WriteDeltaCode(bitStream, delta, tables);

                    const std::int32_t first = ReadInt32(entry, -4);
                    value += 4;
                    const std::int32_t end = WrappedAdd(first, ReadInt32(entry, 0));
                    index = WrappedAdd(index, 1);
                    if (index >= end)
                        break;
                } while (true);
            }
        } else if (tag != 0) {
            std::int32_t index = ReadInt32(entry, -4);
            const std::int32_t initialEnd = WrappedAdd(index, ReadInt32(entry, 0));
            if (index < initialEnd) {
                const unsigned char* value = channelBytes + 8 +
                    static_cast<std::ptrdiff_t>(index) * 4;
                do {
                    const std::int32_t currentForDelta = ReadInt32(value, 0);
                    const std::int32_t delta = WrappedSubtract(ordinaryPrevious, currentForDelta);
                    ordinaryPrevious = ReadInt32(value, 0);
                    WriteDeltaCode(bitStream, delta, tables);

                    const std::int32_t first = ReadInt32(entry, -4);
                    value += 4;
                    const std::int32_t end = WrappedAdd(first, ReadInt32(entry, 0));
                    index = WrappedAdd(index, 1);
                    if (index >= end)
                        break;
                } while (true);
            }
        }

        group = WrappedAdd(group, 1);
        entry += 0x44;
    } while (group < ReadInt32(groupBytes, 0x10));
}

}  // namespace catb::aac::recovered
