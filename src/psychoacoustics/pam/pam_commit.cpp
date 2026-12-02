#include "pam_commit.h"

#include <cstdint>
#include <cstring>

namespace catb::aac::recovered {
namespace {

std::int32_t signedFromBits(const std::uint32_t bits) noexcept
{
    const std::int64_t value = static_cast<std::int64_t>(bits);
    return static_cast<std::int32_t>(bits <= 0x7FFFFFFFu
        ? value : value - 0x100000000LL);
}

std::int32_t add32(const std::int32_t first, const std::int32_t second) noexcept
{
    return signedFromBits(static_cast<std::uint32_t>(first) +
                          static_cast<std::uint32_t>(second));
}

std::int32_t subtract32(const std::int32_t first, const std::int32_t second) noexcept
{
    return signedFromBits(static_cast<std::uint32_t>(first) -
                          static_cast<std::uint32_t>(second));
}

std::uint32_t load32(const void* const base, const std::size_t offset = 0) noexcept
{
    std::uint32_t value;
    std::memcpy(&value, static_cast<const std::uint8_t*>(base) + offset,
                sizeof(value));
    return value;
}

void store32(void* const base, const std::size_t offset,
             const std::uint32_t value) noexcept
{
    std::memcpy(static_cast<std::uint8_t*>(base) + offset, &value,
                sizeof(value));
}

std::uintptr_t signedDwordAddress(
    const void* const base, const std::int32_t index) noexcept
{
    const std::int64_t byteOffset = static_cast<std::int64_t>(index) * 4;
    return reinterpret_cast<std::uintptr_t>(base) +
           static_cast<std::uintptr_t>(byteOffset);
}

std::uintptr_t recordAddress(
    const void* const groupTable, const std::int32_t groupIndex) noexcept
{
    const std::int64_t byteOffset = 0x14LL +
        static_cast<std::int64_t>(groupIndex) *
            static_cast<std::int64_t>(kPamCommitGroupStride);
    return reinterpret_cast<std::uintptr_t>(groupTable) +
           static_cast<std::uintptr_t>(byteOffset);
}

bool matchesUnsignedAdjustmentPredicate(const std::int32_t tag) noexcept
{
    return static_cast<std::uint32_t>(tag) - 14u > 1u;
}

bool selectsScaleAnchor(const std::int32_t tag) noexcept
{
    return tag != 0 && matchesUnsignedAdjustmentPredicate(tag);
}

void subtractScaleAnchor(
    std::int32_t* const scaleAnchor, const std::int32_t selectedScale) noexcept
{
    const std::int32_t current = signedFromBits(load32(scaleAnchor));
    store32(scaleAnchor, 0, static_cast<std::uint32_t>(
        subtract32(current, selectedScale)));
}

void storePointer(void* const base, const std::size_t offset,
                  const void* const value) noexcept
{
    std::memcpy(static_cast<std::uint8_t*>(base) + offset, &value,
                sizeof(value));
}

void* addressWithOffset(const void* const base, const std::uintptr_t offset) noexcept
{
    return reinterpret_cast<void*>(reinterpret_cast<std::uintptr_t>(base) + offset);
}

}  // namespace

void NormalizePamCommitScales(
    const void* const groupTable,
    std::int32_t* const pamValues,
    std::int32_t* const scaleAnchor) noexcept
{
    std::int32_t selectedScale = 0;
    const std::int32_t initialGroupCount = signedFromBits(load32(groupTable, 0x10));
    if (initialGroupCount > 0) {
        std::int32_t groupIndex = 0;
        while (groupIndex < initialGroupCount) {
            const std::uintptr_t record = recordAddress(groupTable, groupIndex);
            const std::int32_t tag = signedFromBits(load32(
                reinterpret_cast<const void*>(record)));
            if (selectsScaleAnchor(tag)) {
                const std::int32_t firstValueIndex = signedFromBits(load32(
                    reinterpret_cast<const void*>(record), 0x04));
                selectedScale = signedFromBits(load32(reinterpret_cast<const void*>(
                    signedDwordAddress(pamValues, firstValueIndex))));
                break;
            }
            groupIndex = add32(groupIndex, 1);
        }
    }

    if (signedFromBits(load32(groupTable, 0x10)) < 1) {
        subtractScaleAnchor(scaleAnchor, selectedScale);
        return;
    }

    std::int32_t groupIndex = 0;
    while (groupIndex < signedFromBits(load32(groupTable, 0x10))) {
        const std::uintptr_t record = recordAddress(groupTable, groupIndex);
        const std::int32_t tag = signedFromBits(load32(
            reinterpret_cast<const void*>(record)));
        if (matchesUnsignedAdjustmentPredicate(tag)) {
            const std::int32_t firstValueIndex = signedFromBits(load32(
                reinterpret_cast<const void*>(record), 0x04));
            const std::int32_t valueCount = signedFromBits(load32(
                reinterpret_cast<const void*>(record), 0x08));
            const std::int32_t initialEnd = add32(firstValueIndex, valueCount);
            if (firstValueIndex < initialEnd) {
                std::int32_t valueIndex = firstValueIndex;
                std::uintptr_t valueAddress = signedDwordAddress(
                    pamValues, firstValueIndex);
                do {
                    const std::int32_t currentValue = signedFromBits(load32(
                        reinterpret_cast<const void*>(valueAddress)));
                    store32(reinterpret_cast<void*>(valueAddress), 0,
                            static_cast<std::uint32_t>(
                                subtract32(currentValue, selectedScale)));
                    valueAddress += 4;
                    valueIndex = add32(valueIndex, 1);

                    const std::int32_t refreshedStart = signedFromBits(load32(
                        reinterpret_cast<const void*>(record), 0x04));
                    const std::int32_t refreshedCount = signedFromBits(load32(
                        reinterpret_cast<const void*>(record), 0x08));
                    const std::int32_t refreshedEnd = add32(
                        refreshedStart, refreshedCount);
                    if (valueIndex >= refreshedEnd)
                        break;
                } while (true);
            }
        }
        groupIndex = add32(groupIndex, 1);
    }

    subtractScaleAnchor(scaleAnchor, selectedScale);
}

void SnapshotPamCommitValues(
    void* const channelState, const std::size_t byteCount) noexcept
{
    auto* const channelBytes = static_cast<std::uint8_t*>(channelState);
    std::memmove(channelBytes + 0x6090, channelBytes + 0x6460, byteCount);
}

void PublishPamGroupMetadata(
    const void* const groupTable,
    void* const encodingState,
    const void* const encoderContext) noexcept
{
    auto* const encodingBytes = static_cast<std::uint8_t*>(encodingState);
    const std::uint32_t gainBits = load32(encodingBytes, 0x3c8);
    store32(encodingBytes, 0x3d0, gainBits);
    storePointer(encodingBytes, 0x3108, addressWithOffset(encoderContext, 0x1b8));
    storePointer(encodingBytes, 0x3110, addressWithOffset(encoderContext, 0x28c));
    std::memmove(encodingBytes + kPamEncodingGroupTableOffset,
                 groupTable, kPamCommitGroupTableBytes);
}

}  // namespace catb::aac::recovered
