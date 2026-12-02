#include "psychoacoustic_core.h"

#include "pam_work_state.h"
#include "detail/pam_storage.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <new>

namespace catb::aac::recovered {
namespace {

constexpr std::size_t kAlignment = 16;
constexpr std::uint32_t kSamples = 1024;
constexpr std::size_t kPairStateBytes = 0xB50;

using NativePair = detail::PamChannelPairStorage;
static_assert(sizeof(NativePair) == 0x18);
static_assert(offsetof(NativePair, state) == 0x10);

template <typename T>
T Read(const void* base, std::size_t offset = 0) noexcept
{
    T value;
    std::memcpy(&value, static_cast<const unsigned char*>(base) + offset,
                sizeof(value));
    return value;
}

template <typename T>
void Write(void* base, std::size_t offset, T value) noexcept
{
    std::memcpy(static_cast<unsigned char*>(base) + offset, &value, sizeof(value));
}

void* Allocate(std::size_t bytes, bool clear) noexcept
{
    void* const result = ::operator new(
        bytes, std::align_val_t{kAlignment}, std::nothrow);
    if (result != nullptr && clear)
        std::memset(result, 0, bytes);
    return result;
}

void Release(void* allocation) noexcept
{
    if (allocation != nullptr)
        ::operator delete(allocation, std::align_val_t{kAlignment});
}

bool ValidLayout(const BitstreamEncoderLayout& layout, bool checkIndices) noexcept
{
    if (layout.channelCount < 1 || layout.channelCount > 8 ||
        layout.elementCount < 1 || layout.elementCount > 8 || layout.elements == nullptr)
        return false;
    std::int32_t nextChannel = 0;
    for (std::int32_t index = 0; index < layout.elementCount; ++index) {
        const BitstreamElementRecord* const record = layout.elements[index];
        if (record == nullptr)
            return false;
        switch (record->type) {
        case 0:
        case 3:
            if (checkIndices && Read<std::int32_t>(record, 8) != nextChannel)
                return false;
            ++nextChannel;
            break;
        case 1:
            if (checkIndices && (Read<std::int32_t>(record, 8) != nextChannel ||
                                 Read<std::int32_t>(record, 12) != nextChannel + 1))
                return false;
            if (Read<std::uint32_t>(record, 0x20) > 2)
                return false;
            nextChannel += 2;
            break;
        case 5:
            break;
        default:
            return false;
        }
        if (nextChannel > layout.channelCount)
            return false;
    }
    return nextChannel == layout.channelCount;
}

bool ValidResources(const PsychoacousticCoreResources& resources) noexcept
{
    if (resources.layout == nullptr || !ValidLayout(*resources.layout, true) ||
        resources.configuration == nullptr || resources.channels == nullptr ||
        resources.modelBlocks == nullptr || resources.sideRecords == nullptr ||
        resources.workDescriptors == nullptr || resources.primaryAnalysis == nullptr ||
        resources.inputConfiguration == nullptr ||
        (resources.processingMode != 0x20 && resources.processingMode != 0x40 &&
         resources.processingMode != 0x60) ||
        (resources.profileWord != 2 && resources.profileWord != 0x17 &&
         resources.profileWord != 0x27))
        return false;
    bool requestedMetadata[8]{};
    bool disabledDecision[8]{};
    std::uint8_t extraBank[8]{};
    const BitstreamEncoderLayout& layout = *resources.layout;
    for (std::int32_t index = 0; index < layout.elementCount; ++index) {
        const auto* const record = layout.elements[index];
        if (record->type == 5)
            continue;
        const auto first = Read<std::uint32_t>(record, 8);
        if (record->type == 0) {
            requestedMetadata[first] = Read<std::uint32_t>(record, 0x14) != 0;
        } else if (record->type == 3) {
            disabledDecision[first] = true;
        } else {
            const auto second = Read<std::uint32_t>(record, 12);
            requestedMetadata[first] = Read<std::uint32_t>(record, 0x2C) != 0;
            requestedMetadata[second] = Read<std::uint32_t>(record, 0x30) != 0;
            extraBank[first] = Read<std::uint8_t>(record, 0x28);
            extraBank[second] = extraBank[first];
        }
    }
    bool needsSecondary = false;
    for (std::int32_t index = 0; index < layout.channelCount; ++index) {
        const auto* const channel = resources.channels[index];
        const auto* const side = resources.sideRecords[index];
        const void* const work = resources.workDescriptors[index];
        const void* const block = resources.modelBlocks[index];
        const void* const metadata = resources.optionalChannelMetadata == nullptr
            ? nullptr : resources.optionalChannelMetadata[index];
        if (channel == nullptr || side == nullptr || work == nullptr || block == nullptr ||
            side->configurationView !=
                static_cast<unsigned char*>(resources.configuration) + 8 ||
            (channel->disableDecision != 0) != disabledDecision[index] ||
            channel->extraAnalysisBank != extraBank[index] ||
            (metadata != nullptr) != requestedMetadata[index] ||
            Read<const void*>(work) != channel->samples ||
            Read<const void*>(work, 8) != channel->plane1e0 ||
            Read<const void*>(block) != channel->plane1e0 ||
            Read<const void*>(block, 8) != channel->segmentPlanes)
            return false;
        needsSecondary = needsSecondary || extraBank[index] != 0;
    }
    return !needsSecondary || resources.secondaryAnalysis != nullptr;
}

// Original 3E5540. Key values remain raw signed DWORDs; insertion order is
// the order of the first matching key in the supplied element list.
void InitializeGroupRouting(void* core, const BitstreamEncoderLayout& layout) noexcept
{
    std::int32_t keyCount = 0;
    const auto appendKey = [&](std::int32_t key) {
        for (std::int32_t index = 0; index < keyCount; ++index) {
            if (Read<std::int32_t>(core, 0x1B4 + static_cast<std::size_t>(index) * 4) == key)
                return;
        }
        Write(core, 0x1B4 + static_cast<std::size_t>(keyCount) * 4, key);
        ++keyCount;
    };
    for (std::int32_t index = 0; index < layout.elementCount; ++index) {
        const auto* const record = layout.elements[index];
        if (record->type == 0 || record->type == 3)
            appendKey(Read<std::int32_t>(record, 0x0C));
        else if (record->type == 1) {
            appendKey(Read<std::int32_t>(record, 0x10));
            appendKey(Read<std::int32_t>(record, 0x14));
        }
    }
    for (std::int32_t index = 0; index < layout.elementCount; ++index) {
        const auto* const record = layout.elements[index];
        if (record->type == 5)
            continue;
        const auto first = Read<std::uint32_t>(record, 8);
        if (record->type == 1) {
            const auto second = Read<std::uint32_t>(record, 12);
            Write(core, 0x1D4 + first * 4, Read<std::int32_t>(record, 0x10));
            Write(core, 0x1D4 + second * 4, Read<std::int32_t>(record, 0x14));
            Write(core, 0x1F4 + first, std::uint8_t{1});
            Write(core, 0x1F4 + second, std::uint8_t{1});
        } else {
            Write(core, 0x1D4 + first * 4, Read<std::int32_t>(record, 0x0C));
            Write(core, 0x1F4 + first, std::uint8_t{0});
        }
    }
    Write(core, 0x1B0, keyCount);
}

}  // namespace

struct OwnedPsychoacousticCore {
    alignas(16) unsigned char native[kPsychoacousticCoreNativeBytes]{};
    NativePair pairs[4]{};
    PamSidePayloadRecord* pairSides[4][2]{};
    void* candidateWorks[8]{};
    void* candidateSamples[8]{};
};

std::int32_t AssignPsychoacousticLayoutChannels(
    BitstreamEncoderLayout& layout) noexcept
{
    if (!ValidLayout(layout, false))
        return -6;
    std::int32_t nextChannel = 0;
    for (std::int32_t index = 0; index < layout.elementCount; ++index) {
        auto* const record = const_cast<BitstreamElementRecord*>(layout.elements[index]);
        if (record->type == 5)
            continue;
        Write(record, 8, nextChannel);
        if (record->type == 1) {
            Write(record, 12, nextChannel + 1);
            nextChannel += 2;
        } else {
            ++nextChannel;
        }
    }
    return 0;
}

void DestroyOwnedPsychoacousticCore(OwnedPsychoacousticCore* owner) noexcept
{
    if (owner == nullptr)
        return;
    for (std::size_t channel = 0; channel < 8; ++channel) {
        Release(owner->candidateSamples[channel]);
        Release(owner->candidateWorks[channel]);
    }
    for (std::size_t pair = 0; pair < 4; ++pair) {
        Release(owner->pairSides[pair][0]);
        Release(owner->pairSides[pair][1]);
        Release(owner->pairs[pair].state);
    }
    delete owner;
}

std::int32_t CreateOwnedPsychoacousticCore(
    OwnedPsychoacousticCore** out,
    const PsychoacousticCoreResources& resources) noexcept
{
    if (out == nullptr)
        return -8;
    if (!ValidResources(resources))
        return -6;
    auto* const owner = new (std::nothrow) OwnedPsychoacousticCore;
    if (owner == nullptr)
        return -9;
    void* const core = owner->native;
    ::new (static_cast<void*>(owner->native + 0x10)) AnalysisInputChannel*[8];
    ::new (static_cast<void*>(owner->native + 0x110)) void*[8];
    ::new (static_cast<void*>(owner->native + 0x150)) void*[8];
    ::new (static_cast<void*>(owner->native + 0x190)) std::uint32_t[8];
    const BitstreamEncoderLayout& layout = *resources.layout;
    Write(core, 0, layout.channelCount);
    Write(core, 4, kSamples);
    Write(core, 8, resources.configuration);
    Write(core, 0x268, resources.primaryAnalysis);
    Write(core, 0x270, resources.secondaryAnalysis);
    Write(core, 0x278, resources.inputConfiguration);
    Write(core, 0x280, resources.processingMode);
    Write(core, 0x290, resources.profileWord);
    for (std::int32_t channel = 0; channel < layout.channelCount; ++channel) {
        const std::size_t offset = static_cast<std::size_t>(channel) * 8;
        Write(core, 0x10 + offset, resources.channels[channel]);
        Write(core, 0x50 + offset, resources.optionalChannelMetadata == nullptr
            ? nullptr : resources.optionalChannelMetadata[channel]);
        Write(core, 0x90 + offset, resources.modelBlocks[channel]);
        Write(core, 0xD0 + offset, resources.sideRecords[channel]);
        Write(core, 0x110 + offset, resources.workDescriptors[channel]);
    }

    std::uint32_t pairCount = 0;
    for (std::int32_t index = 0; index < layout.elementCount; ++index) {
        const auto* const record = layout.elements[index];
        if (record->type == 3)
            Write(core, 0x260 + Read<std::uint32_t>(record, 8), std::uint8_t{1});
        if (record->type != 1)
            continue;
        NativePair& pair = owner->pairs[pairCount];
        pair.channels.firstChannel = Read<std::int32_t>(record, 8);
        pair.channels.secondChannel = Read<std::int32_t>(record, 12);
        if (resources.profileWord == 0x27) {
            pair.commonWindow = 1;
            pair.updateCommonWindow = 0;
        } else {
            const auto mode = Read<std::uint32_t>(record, 0x20);
            pair.commonWindow = mode == 1 ? 1 : 0;
            pair.updateCommonWindow = mode != 0 ? 1 : 0;
        }
        pair.selection = Read<std::uint8_t>(record, 0x24);
        pair.refinement = Read<std::uint8_t>(record, 0x28);
        Write(core, 0x240 + static_cast<std::size_t>(pairCount) * 8, &pair);
        if (pair.selection != 0 || pair.refinement != 0) {
            pair.state = Allocate(kPairStateBytes, true);
            if (pair.state == nullptr) {
                DestroyOwnedPsychoacousticCore(owner);
                return -9;
            }
            detail::BeginPamPairModelStorage(pair.state);
            const std::int32_t pairChannels[2] = {
                pair.channels.firstChannel, pair.channels.secondChannel};
            for (std::size_t sideIndex = 0; sideIndex < 2; ++sideIndex) {
                void* const sideStorage = Allocate(sizeof(PamSidePayloadRecord), true);
                auto* const side = sideStorage == nullptr ? nullptr :
                    ::new (sideStorage) PamSidePayloadRecord;
                owner->pairSides[pairCount][sideIndex] = side;
                if (side == nullptr) {
                    DestroyOwnedPsychoacousticCore(owner);
                    return -9;
                }
                side->configurationView =
                    static_cast<unsigned char*>(resources.configuration) + 8;
                Write(pair.state, 0xB40 + sideIndex * 8, side);
                const auto channel = static_cast<std::size_t>(pairChannels[sideIndex]);
                void* const work = Allocate(kPamWorkDescriptorBytes, true);
                owner->candidateWorks[channel] = work;
                void* const samples = Allocate(kSamples * sizeof(float), false);
                owner->candidateSamples[channel] = samples;
                if (work == nullptr || samples == nullptr) {
                    DestroyOwnedPsychoacousticCore(owner);
                    return -9;
                }
                detail::BeginPamWorkStorage(work);
                ::new (samples) float[kSamples];
                Write(work, 0, samples);
                Write(core, 0x150 + channel * 8, work);
            }
        }
        ++pairCount;
    }
    Write(core, 0x23C, pairCount);
    InitializeGroupRouting(core, layout);
    *out = owner;
    return 0;
}

unsigned char* GetOwnedPsychoacousticCoreNativeView(
    OwnedPsychoacousticCore* owner) noexcept
{
    return owner == nullptr ? nullptr : owner->native;
}

const unsigned char* GetOwnedPsychoacousticCoreNativeView(
    const OwnedPsychoacousticCore* owner) noexcept
{
    return owner == nullptr ? nullptr : owner->native;
}

}  // namespace catb::aac::recovered
