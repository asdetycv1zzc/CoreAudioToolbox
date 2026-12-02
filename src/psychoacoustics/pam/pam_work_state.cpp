#include "pam_work_state.h"

#include "detail/pam_storage.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <new>

namespace catb::aac::recovered {
namespace {

struct ChannelStorage {
    alignas(16) unsigned char work[kPamWorkDescriptorBytes]{};
    alignas(16) PamSidePayloadRecord side{};
};

static_assert(alignof(ChannelStorage) >= 16);

template <typename T>
void Store(void* base, std::size_t offset, T value) noexcept
{
    std::memcpy(static_cast<unsigned char*>(base) + offset, &value,
                sizeof(value));
}

bool HasChannelStorage(const AnalysisInputChannel* channel) noexcept
{
    if (channel == nullptr || channel->samples == nullptr ||
        channel->transformed == nullptr ||
        channel->alternateTransformed == nullptr || channel->plane1e0 == nullptr)
        return false;
    for (std::size_t row = 0; row < 8; ++row) {
        if (channel->segmentPlanes[row] == nullptr ||
            channel->segmentInputs[row][0] == nullptr ||
            channel->segmentInputs[row][1] == nullptr)
            return false;
    }
    return true;
}

}  // namespace

struct OwnedPamWorkState {
    std::uint32_t channelCount = 0;
    ChannelStorage* storage = nullptr;
};

std::int32_t CreateOwnedPamWorkState(
    OwnedPamWorkState** out, const void* nativeConfiguration,
    AnalysisInputChannel* const* channels, std::uint32_t channelCount) noexcept
{
    if (out == nullptr)
        return -8;
    if (nativeConfiguration == nullptr || channels == nullptr ||
        channelCount == 0 || channelCount > 8)
        return -6;
    for (std::uint32_t channel = 0; channel < channelCount; ++channel) {
        if (!HasChannelStorage(channels[channel]))
            return -6;
    }

    auto* const owner = new (std::nothrow) OwnedPamWorkState{};
    if (owner == nullptr)
        return -9;
    owner->channelCount = channelCount;
    owner->storage = new (std::nothrow) ChannelStorage[channelCount]{};
    if (owner->storage == nullptr) {
        delete owner;
        return -9;
    }

    const auto* const configurationSlot =
        static_cast<const unsigned char*>(nativeConfiguration) + 8;
    for (std::uint32_t index = 0; index < channelCount; ++index) {
        ChannelStorage& destination = owner->storage[index];
        detail::BeginPamWorkStorage(destination.work);
        AnalysisInputChannel* const channel = channels[index];
        // 3FACE0 -> 3F99B0 returns the slot address (configuration+8).
        destination.side.configurationView = configurationSlot;

        // Original 3D3830 channel binding loop, after all child constructors.
        Store(destination.work, 0x00, channel->samples);
        Store(destination.work, 0x08, channel->plane1e0);
        Store(destination.work, 0x10, channel->segmentPlanes);
        Store(destination.work, 0x9C0, &channel->transformed);
        Store(destination.work, 0x9C8, &channel->segmentInputs[0][0]);
    }
    *out = owner;
    return 0;
}

void* GetOwnedPamWorkDescriptor(
    OwnedPamWorkState* owner, std::uint32_t channelIndex) noexcept
{
    return owner != nullptr && channelIndex < owner->channelCount
        ? owner->storage[channelIndex].work : nullptr;
}

const void* GetOwnedPamWorkDescriptor(
    const OwnedPamWorkState* owner, std::uint32_t channelIndex) noexcept
{
    return owner != nullptr && channelIndex < owner->channelCount
        ? owner->storage[channelIndex].work : nullptr;
}

PamSidePayloadRecord* GetOwnedPamSidePayload(
    OwnedPamWorkState* owner, std::uint32_t channelIndex) noexcept
{
    return owner != nullptr && channelIndex < owner->channelCount
        ? &owner->storage[channelIndex].side : nullptr;
}

const PamSidePayloadRecord* GetOwnedPamSidePayload(
    const OwnedPamWorkState* owner, std::uint32_t channelIndex) noexcept
{
    return owner != nullptr && channelIndex < owner->channelCount
        ? &owner->storage[channelIndex].side : nullptr;
}

void DestroyOwnedPamWorkState(OwnedPamWorkState* owner) noexcept
{
    if (owner == nullptr)
        return;
    delete[] owner->storage;
    delete owner;
}

}  // namespace catb::aac::recovered
