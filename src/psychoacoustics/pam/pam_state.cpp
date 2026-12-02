#include "pam_state.h"

#include "pam_encoding_views.h"
#include "pam_initialization_tables.h"
#include "detail/pam_storage.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <new>

namespace catb::aac::recovered {

struct OwnedPamState {
    void* owner = nullptr;
    void* tBuffers[kOwnedPamMaximumChannels]{};
    void* auxiliaryBuffers[kOwnedPamMaximumChannels]{};
    void* channelStates[kOwnedPamMaximumChannels]{};
    std::int32_t channelCount = 0;
};

namespace {

static_assert(sizeof(void*) == 8);
static_assert(sizeof(std::int32_t) == 4);
static_assert(kPamETableOffset + kOwnedPamMaximumChannels * sizeof(void*) == 0x330);
static_assert(kOwnedPamProcessingPrefixBytes <= kOwnedPamOwnerAllocationBytes);

constexpr std::size_t kAlignment = 16;
constexpr std::size_t kAuxiliaryTableOffset = 0x40;
constexpr std::int32_t kNullOutputError = -8;
constexpr std::int32_t kConfigurationError = -6;
constexpr std::int32_t kAllocationError = -9;

struct ResolvedGroups {
    std::int32_t uniqueCount = 0;
    std::int32_t uniqueValues[kOwnedPamMaximumChannels]{};
    std::int32_t channelValues[kOwnedPamMaximumChannels]{};
    std::uint8_t paired[kOwnedPamMaximumChannels]{};
    bool assigned[kOwnedPamMaximumChannels]{};
    std::int32_t channelsPerGroup[kOwnedPamMaximumChannels]{};
};

template <class T>
void store(void* base, std::size_t offset, T value) noexcept
{
    std::memcpy(static_cast<unsigned char*>(base) + offset, &value, sizeof(value));
}

void* allocateAlignedBytes(std::size_t byteCount) noexcept
{
    return ::operator new(byteCount, std::align_val_t{kAlignment}, std::nothrow);
}

void releaseAlignedBytes(void*& allocation) noexcept
{
    if (allocation != nullptr) {
        ::operator delete(allocation, std::align_val_t{kAlignment});
        allocation = nullptr;
    }
}

bool addChannelMapping(ResolvedGroups& groups, std::int32_t channelCount,
                       std::int32_t channel, std::int32_t groupValue,
                       std::uint8_t paired) noexcept
{
    if (channel < 0 || channel >= channelCount || groups.assigned[channel])
        return false;

    std::int32_t groupIndex = 0;
    while (groupIndex < groups.uniqueCount && groups.uniqueValues[groupIndex] != groupValue)
        ++groupIndex;
    if (groupIndex == groups.uniqueCount) {
        if (groups.uniqueCount == kOwnedPamMaximumChannels)
            return false;
        groups.uniqueValues[groupIndex] = groupValue;
        ++groups.uniqueCount;
    }
    if (++groups.channelsPerGroup[groupIndex] > 2)
        return false;

    groups.channelValues[channel] = groupValue;
    groups.paired[channel] = paired;
    groups.assigned[channel] = true;
    return true;
}

bool resolveGroups(const PamOwnerConfiguration& configuration,
                   ResolvedGroups& groups) noexcept
{
    if (configuration.channelCount < 1 ||
        configuration.channelCount > kOwnedPamMaximumChannels ||
        configuration.elementCount < 1 ||
        configuration.elementCount > kOwnedPamMaximumChannels ||
        configuration.elements == nullptr)
        return false;

    // Native 3E5540 appends each first-seen group in element order, with the
    // first group of a type-1 pair preceding its second group. The typed input
    // preserves that traversal and the native DWORD/BYTE field widths.
    for (std::int32_t index = 0; index < configuration.elementCount; ++index) {
        const PamOwnerElement& element = configuration.elements[index];
        if (element.type < 0 || element.type > 3)
            return false;
        const std::uint8_t paired = element.type == 1 ? 1 : 0;
        if (!addChannelMapping(groups, configuration.channelCount,
                               element.firstChannel, element.firstGroup, paired))
            return false;
        if (element.type == 1 &&
            !addChannelMapping(groups, configuration.channelCount,
                               element.secondChannel, element.secondGroup, paired))
            return false;
    }
    for (std::int32_t channel = 0; channel < configuration.channelCount; ++channel) {
        if (!groups.assigned[channel])
            return false;
    }
    return true;
}

void initializeOwnerMetadata(void* owner,
                             const PamOwnerConfiguration& configuration,
                             const ResolvedGroups& groups) noexcept
{
    store(owner, 0xC0, configuration.channelCount);
    store(owner, 0xC4, configuration.ownerWordC4);
    store(owner, 0x338, configuration.ownerWord338);
    store(owner, 0x340, configuration.ownerWord340);
    store(owner, 0x108, groups.uniqueCount);
    for (std::int32_t group = 0; group < groups.uniqueCount; ++group)
        store(owner, 0x10C + static_cast<std::size_t>(group) * 4,
              groups.uniqueValues[group]);
    for (std::int32_t channel = 0; channel < configuration.channelCount; ++channel) {
        store(owner, 0x12C + static_cast<std::size_t>(channel) * 4,
              groups.channelValues[channel]);
        store(owner, 0x14C + static_cast<std::size_t>(channel), groups.paired[channel]);
    }
    store(owner, 0x2CC, std::int32_t{90});
}

bool initializeProcessingLengthTables(void* owner) noexcept
{
    // Original 408D00. In particular, entry zero is 9: the native numerator
    // adds 31 before dividing by 31. Preserve that expression exactly.
    for (std::uint32_t index = 0; index < 53; ++index) {
        const std::uint32_t value = 4u + ((index + 31u) / 31u) * 5u;
        store(owner, 0x1B8 + static_cast<std::size_t>(index) * 4, value);
    }
    for (std::uint32_t index = 0; index < 16; ++index) {
        const std::uint32_t value = index < 7 ? 7u : (index < 14 ? 10u : 13u);
        store(owner, 0x28C + static_cast<std::size_t>(index) * 4, value);
    }
    return InitializePamInitializationTables(owner);
}

}  // namespace

std::int32_t CreateOwnedPamState(
    OwnedPamState** outState, const PamOwnerConfiguration& configuration) noexcept
{
    if (outState == nullptr)
        return kNullOutputError;

    ResolvedGroups groups;
    if (!resolveGroups(configuration, groups))
        return kConfigurationError;

    auto* const state = new (std::nothrow) OwnedPamState{};
    if (state == nullptr)
        return kAllocationError;
    state->channelCount = configuration.channelCount;
    state->owner = allocateAlignedBytes(kOwnedPamOwnerAllocationBytes);
    if (state->owner == nullptr) {
        DestroyOwnedPamState(state);
        return kAllocationError;
    }
    auto* const ownerBytes = static_cast<unsigned char*>(state->owner);
    ::new (static_cast<void*>(ownerBytes + kPamTTableOffset)) void*[8];
    ::new (static_cast<void*>(ownerBytes + kAuxiliaryTableOffset)) void*[8];
    ::new (static_cast<void*>(ownerBytes + kPamGTableOffset)) void*[8];
    ::new (static_cast<void*>(ownerBytes + kPamETableOffset)) void*[8];
    ::new (static_cast<void*>(ownerBytes + 0x1B8)) std::int32_t[53];
    ::new (static_cast<void*>(ownerBytes + 0x28C)) std::int32_t[16];
    ::new (static_cast<void*>(ownerBytes + kPamLookupTableOffset)) float[kPamLookupTableFloats];
    // Native 3EA0C0 clears the complete owner before its producers fill the
    // metadata and constructor tables.
    std::memset(state->owner, 0, kOwnedPamOwnerAllocationBytes);

    for (std::int32_t channel = 0; channel < state->channelCount; ++channel) {
        state->tBuffers[channel] = allocateAlignedBytes(kOwnedPamChannelBufferBytes);
        if (state->tBuffers[channel] == nullptr) {
            DestroyOwnedPamState(state);
            return kAllocationError;
        }
        ::new (state->tBuffers[channel]) std::int32_t[kOwnedPamChannelBufferBytes / sizeof(std::int32_t)];
        store(state->owner, kPamTTableOffset + static_cast<std::size_t>(channel) * 8,
              state->tBuffers[channel]);
        state->auxiliaryBuffers[channel] = allocateAlignedBytes(kOwnedPamChannelBufferBytes);
        if (state->auxiliaryBuffers[channel] == nullptr) {
            DestroyOwnedPamState(state);
            return kAllocationError;
        }
        store(state->owner, kAuxiliaryTableOffset + static_cast<std::size_t>(channel) * 8,
              state->auxiliaryBuffers[channel]);
    }

    initializeOwnerMetadata(state->owner, configuration, groups);
    for (std::int32_t channel = 0; channel < state->channelCount; ++channel) {
        void* const channelState = allocateAlignedBytes(kOwnedPamChannelStateBytes);
        state->channelStates[channel] = channelState;
        if (channelState == nullptr) {
            DestroyOwnedPamState(state);
            return kAllocationError;
        }
        ::new (channelState) detail::PamChannelStorage;
        // Original 408E00 initializes these two DWORDs without clearing G.
        store(channelState, 0x56E4, configuration.channelWord56e4);
        store(channelState, 0x6458, std::int32_t{-100});
        BindPamChannelViews(state->owner, static_cast<std::size_t>(channel),
                            state->tBuffers[channel], channelState);
    }
    if (!initializeProcessingLengthTables(state->owner)) {
        DestroyOwnedPamState(state);
        return kAllocationError;
    }
    *outState = state;
    return 0;
}

void* GetOwnedPamOwner(OwnedPamState* state) noexcept
{
    return state != nullptr ? state->owner : nullptr;
}

const void* GetOwnedPamOwner(const OwnedPamState* state) noexcept
{
    return state != nullptr ? state->owner : nullptr;
}

void DestroyOwnedPamState(OwnedPamState* state) noexcept
{
    if (state == nullptr)
        return;

    for (std::int32_t channel = 0; channel < state->channelCount; ++channel) {
        releaseAlignedBytes(state->channelStates[channel]);
        releaseAlignedBytes(state->tBuffers[channel]);
        releaseAlignedBytes(state->auxiliaryBuffers[channel]);
        if (state->owner != nullptr) {
            const std::size_t slot = static_cast<std::size_t>(channel) * 8;
            store(state->owner, kPamTTableOffset + slot, static_cast<void*>(nullptr));
            store(state->owner, kAuxiliaryTableOffset + slot, static_cast<void*>(nullptr));
            store(state->owner, kPamETableOffset + slot, static_cast<void*>(nullptr));
        }
    }
    DestroyPamInitializationTables(state->owner);
    releaseAlignedBytes(state->owner);
    delete state;
}

}  // namespace catb::aac::recovered
