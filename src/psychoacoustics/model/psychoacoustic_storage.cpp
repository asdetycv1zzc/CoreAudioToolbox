#include "psychoacoustic_storage.h"

#include "analysis_primitives.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <new>

namespace catb::aac::recovered {
namespace {

constexpr std::size_t kAlignment = 16;
constexpr std::size_t kBlockBytes = 0xD90;
constexpr std::uint32_t kHistoryRows = 3;
constexpr std::uint32_t kFrameSamples = 1024;
constexpr std::uint32_t kMaximumChannels = 8;

struct HistoryState {
    std::uint32_t rowElements;
    std::uint32_t filledRows;
    std::uint32_t capacity;
    std::uint32_t reserved0c;
    float* samples;
    float** rows;
};

static_assert(sizeof(void*) == 8);
static_assert(sizeof(HistoryState) == 0x20);
static_assert(offsetof(HistoryState, samples) == 0x10);
static_assert(offsetof(HistoryState, rows) == 0x18);

struct OwnedBlock {
    alignas(kAlignment) unsigned char state[kBlockBytes]{};
    void* sampleAllocations[23]{};
    std::size_t sampleAllocationCount = 0;
    alignas(kAlignment) float* firstShortRows[8]{};
    alignas(kAlignment) float* secondShortRows[8]{};
    HistoryState* histories[3]{};
};

template <typename T>
T Load(const void* base, std::size_t offset) noexcept
{
    T value;
    std::memcpy(&value, static_cast<const unsigned char*>(base) + offset,
                sizeof(value));
    return value;
}

template <typename T>
void Store(void* base, std::size_t offset, T value) noexcept
{
    std::memcpy(static_cast<unsigned char*>(base) + offset, &value,
                sizeof(value));
}

float* Allocate(std::size_t bytes) noexcept
{
    void* const storage = ::operator new(bytes, std::align_val_t{kAlignment}, std::nothrow);
    return storage == nullptr ? nullptr : ::new (storage) float[bytes / sizeof(float)];
}

void Release(void* allocation) noexcept
{
    if (allocation != nullptr)
        ::operator delete(allocation, std::align_val_t{kAlignment});
}

std::uint32_t RoundFour(std::uint32_t count) noexcept
{
    return (count + 3u) & ~3u;
}

void DestroyHistory(HistoryState* history) noexcept
{
    if (history == nullptr)
        return;
    Release(history->samples);
    delete[] history->rows;
    delete history;
}

HistoryState* CreateHistory(std::uint32_t rowElements) noexcept
{
    auto* const history = new (std::nothrow) HistoryState{};
    if (history == nullptr)
        return nullptr;

    history->rowElements = rowElements;
    history->capacity = kHistoryRows;
    history->rows = new (std::nothrow) float*[kHistoryRows];
    history->samples = static_cast<float*>(Allocate(
        static_cast<std::size_t>(rowElements) * kHistoryRows * sizeof(float)));
    if (history->rows == nullptr || history->samples == nullptr) {
        DestroyHistory(history);
        return nullptr;
    }
    // With depth three, 412070 takes the scalar row-pointer initialization path.
    for (std::uint32_t row = 0; row < kHistoryRows; ++row)
        history->rows[row] = history->samples + row * rowElements;
    return history;
}

float* RotateHistoryRow(HistoryState* history) noexcept
{
    std::uint32_t index = history->capacity - 1u;
    float* const last = history->rows[index];
    if (index != 0) {
        do {
            const std::uint32_t previous = index - 1u;
            history->rows[index] = history->rows[previous];
            index = previous;
        } while (index != 0);
    }
    history->rows[0] = last;
    return last;
}

void AdvanceHistoryDepth(HistoryState* history) noexcept
{
    const std::uint32_t next = history->filledRows + 1u;
    history->filledRows = history->capacity <= next ? history->capacity : next;
}

float* AllocateBlockSamples(OwnedBlock* block, std::uint32_t elements) noexcept
{
    auto* const samples = static_cast<float*>(Allocate(
        static_cast<std::size_t>(elements) * sizeof(float)));
    if (samples != nullptr)
        block->sampleAllocations[block->sampleAllocationCount++] = samples;
    return samples;
}

bool AllocateBlockField(OwnedBlock* block, std::size_t offset,
                        std::uint32_t elements) noexcept
{
    float* const samples = AllocateBlockSamples(block, elements);
    Store(block->state, offset, samples);
    return samples != nullptr;
}

void DestroyBlock(OwnedBlock* block) noexcept
{
    if (block == nullptr)
        return;
    for (auto* history : block->histories)
        DestroyHistory(history);
    for (std::size_t i = 0; i < block->sampleAllocationCount; ++i)
        Release(block->sampleAllocations[i]);
    delete block;
}

OwnedBlock* CreateBlock(void* parameters,
                        const PsychoacousticChannelSources& sources,
                        std::uint32_t partitionCount,
                        std::uint32_t longCount,
                        std::uint32_t shortCount) noexcept
{
    auto* const block = new (std::nothrow) OwnedBlock{};
    if (block == nullptr)
        return nullptr;
    ::new (static_cast<void*>(block->state + 0x7EC)) float[120];
    ::new (static_cast<void*>(block->state + 0x9CC)) float[120];

    // Preserve the actual 3EFF90 allocation sequence and rounded extents.
    if (!AllocateBlockField(block, 0x10, partitionCount) ||
        !AllocateBlockField(block, 0x18, RoundFour(partitionCount)) ||
        !AllocateBlockField(block, 0x20, partitionCount) ||
        !AllocateBlockField(block, 0x28, RoundFour(partitionCount)) ||
        !AllocateBlockField(block, 0x48, RoundFour(longCount)) ||
        !AllocateBlockField(block, 0x38, RoundFour(longCount)) ||
        !AllocateBlockField(block, 0x30, shortCount)) {
        DestroyBlock(block);
        return nullptr;
    }

    Store(block->state, 0x40, block->firstShortRows);
    for (std::uint32_t row = 0; row < 8; ++row) {
        block->firstShortRows[row] = AllocateBlockSamples(
            block, RoundFour(shortCount));
        if (block->firstShortRows[row] == nullptr) {
            DestroyBlock(block);
            return nullptr;
        }
    }
    Store(block->state, 0x50, block->secondShortRows);
    for (std::uint32_t row = 0; row < 8; ++row) {
        block->secondShortRows[row] = AllocateBlockSamples(
            block, RoundFour(shortCount));
        if (block->secondShortRows[row] == nullptr) {
            DestroyBlock(block);
            return nullptr;
        }
    }

    block->histories[0] = CreateHistory(longCount);
    Store(block->state, 0x58, block->histories[0]);
    if (block->histories[0] == nullptr) {
        DestroyBlock(block);
        return nullptr;
    }
    const float* const firstSeed = Load<const float*>(parameters, 0xA0);
    for (std::uint32_t row = 0; row < kHistoryRows; ++row)
        PushPsychoacousticHistory(block->histories[0], firstSeed);

    block->histories[1] = CreateHistory(shortCount);
    Store(block->state, 0x60, block->histories[1]);
    if (block->histories[1] == nullptr) {
        DestroyBlock(block);
        return nullptr;
    }
    const float* const secondSeed = Load<const float*>(parameters, 0xA8);
    for (std::uint32_t row = 0; row < kHistoryRows; ++row)
        PushPsychoacousticHistory(block->histories[1], secondSeed);

    // The native third call reloads the original second argument (frame length)
    // into R8D. Its decompiled C omits that argument; caller ASM establishes it.
    block->histories[2] = CreateHistory(kFrameSamples);
    Store(block->state, 0x68, block->histories[2]);
    if (block->histories[2] == nullptr) {
        DestroyBlock(block);
        return nullptr;
    }
    for (std::uint32_t row = 0; row < kHistoryRows; ++row)
        PushZeroPsychoacousticHistory(block->histories[2]);

    Store<std::uint32_t>(block->state, 0x70, 0xC1F00000u);
    Store<std::uint32_t>(block->state, 0x74, 0u);
    Store<std::uint8_t>(block->state, 0x78, 0u);

    // These source aliases are established later by the native 3D3830 caller.
    Store(block->state, 0, sources.longSource);
    Store(block->state, 8, sources.shortSources);
    return block;
}

}  // namespace

struct OwnedPsychoacousticStorage {
    unsigned char* parameters = nullptr;
    std::uint32_t channelCount = 0;
    alignas(kAlignment) void* workspace[26]{};
    OwnedBlock* blocks[kMaximumChannels]{};
};

std::uint64_t PushPsychoacousticHistory(
    void* historyObject, const float* source) noexcept
{
    auto* const history = static_cast<HistoryState*>(historyObject);
    float* const first = RotateHistoryRow(history);
    std::memmove(first, source,
                 static_cast<std::size_t>(history->rowElements) * sizeof(float));
    AdvanceHistoryDepth(history);
    return 1;
}

std::uint64_t PushZeroPsychoacousticHistory(void* historyObject) noexcept
{
    auto* const history = static_cast<HistoryState*>(historyObject);
    float* const first = RotateHistoryRow(history);
    BackendZeroAnalysisWindowBindings().processRegion(
        first, static_cast<int>(history->rowElements));
    AdvanceHistoryDepth(history);
    return 1;
}

std::int32_t CreateOwnedPsychoacousticStorage(
    OwnedPsychoacousticStorage** out, void* parameters,
    const PsychoacousticChannelSources* sources,
    std::uint32_t channelCount) noexcept
{
    if (out == nullptr)
        return -8;
    if (parameters == nullptr || sources == nullptr || channelCount == 0 ||
        channelCount > kMaximumChannels)
        return -6;

    const std::int32_t partitionCount = Load<std::int32_t>(parameters, 0x28);
    const std::int32_t longCount = Load<std::int32_t>(parameters, 0x2C);
    const std::int32_t shortCount = Load<std::int32_t>(parameters, 0x30);
    if (partitionCount < 1 || partitionCount > 1024 || longCount < 1 ||
        longCount > 52 || shortCount < 1 || shortCount > 15 ||
        Load<const float*>(parameters, 0xA0) == nullptr ||
        Load<const float*>(parameters, 0xA8) == nullptr ||
        Load<void*>(parameters, 0x1B8) != nullptr)
        return -6;
    for (std::uint32_t channel = 0; channel < channelCount; ++channel) {
        if (sources[channel].longSource == nullptr ||
            sources[channel].shortSources == nullptr)
            return -6;
        for (std::uint32_t row = 0; row < 8; ++row) {
            if (sources[channel].shortSources[row] == nullptr)
                return -6;
        }
    }

    auto* const owner = new (std::nothrow) OwnedPsychoacousticStorage{};
    if (owner == nullptr)
        return -9;
    owner->parameters = static_cast<unsigned char*>(parameters);
    owner->channelCount = channelCount;

    const auto partitions = static_cast<std::uint32_t>(partitionCount);
    const auto shortBands = static_cast<std::uint32_t>(shortCount);
    const std::uint32_t roundedPartitions = RoundFour(partitions);
    const std::uint32_t roundedShortBands = RoundFour(shortBands);
    const std::uint32_t lengths[26] = {
        RoundFour(kFrameSamples),
        roundedShortBands, roundedShortBands, roundedShortBands,
        roundedShortBands, roundedShortBands, roundedShortBands,
        roundedShortBands, roundedShortBands,
        partitions, partitions, partitions, partitions,
        roundedPartitions, roundedShortBands, shortBands, shortBands,
        8, roundedPartitions,
        partitions, partitions, partitions, partitions, partitions,
        roundedPartitions, roundedPartitions
    };
    for (std::size_t slot = 0; slot < 26; ++slot) {
        owner->workspace[slot] = Allocate(
            static_cast<std::size_t>(lengths[slot]) * sizeof(float));
        if (owner->workspace[slot] == nullptr) {
            DestroyOwnedPsychoacousticStorage(owner);
            return -9;
        }
    }
    for (std::uint32_t channel = 0; channel < channelCount; ++channel) {
        owner->blocks[channel] = CreateBlock(
            parameters, sources[channel], partitions,
            static_cast<std::uint32_t>(longCount), shortBands);
        if (owner->blocks[channel] == nullptr) {
            DestroyOwnedPsychoacousticStorage(owner);
            return -9;
        }
    }

    Store<void*>(parameters, 0x1B8, owner->workspace);
    *out = owner;
    return 0;
}

void* GetOwnedPsychoacousticBlockState(
    OwnedPsychoacousticStorage* owner, std::uint32_t channelIndex) noexcept
{
    return owner != nullptr && channelIndex < owner->channelCount
        ? owner->blocks[channelIndex]->state : nullptr;
}

const void* GetOwnedPsychoacousticBlockState(
    const OwnedPsychoacousticStorage* owner, std::uint32_t channelIndex) noexcept
{
    return owner != nullptr && channelIndex < owner->channelCount
        ? owner->blocks[channelIndex]->state : nullptr;
}

void DestroyOwnedPsychoacousticStorage(
    OwnedPsychoacousticStorage* owner) noexcept
{
    if (owner == nullptr)
        return;
    if (owner->parameters != nullptr &&
        Load<void*>(owner->parameters, 0x1B8) == owner->workspace)
        Store<void*>(owner->parameters, 0x1B8, nullptr);
    for (OwnedBlock* block : owner->blocks)
        DestroyBlock(block);
    for (void* allocation : owner->workspace)
        Release(allocation);
    delete owner;
}

}  // namespace catb::aac::recovered
