#ifndef CATB_AAC_RECOVERED_BIT_RESERVOIR_H
#define CATB_AAC_RECOVERED_BIT_RESERVOIR_H

#include "frame_assembly.h"

#include <cstddef>
#include <cstdint>

namespace catb::aac::recovered {

struct BitReservoirState {
    std::int32_t field_00;
    std::int32_t field_04;
    std::int32_t field_08;
    std::int32_t field_0C;
    std::uint32_t field_10;
    float field_14;
    float field_18;
    std::uint32_t field_1C;
    std::uint32_t reserved_20;
    std::int32_t field_24;
    std::uint32_t reserved_28;
    std::int32_t reservoirBits;
    std::int32_t reservoirLimitBits;
    std::int32_t field_34;
};

struct BitReservoirInitialization {
    std::int32_t numerator;
    std::int32_t denominator;
    std::int32_t channelCount;
    std::int32_t frameTotal;
    std::int32_t sampleRate;
    std::int32_t frameLength;
    std::uint16_t mode;
    std::uint32_t initialValue;
};

using BitReservoirZeroedAllocate = void* (*)(
    unsigned long long count, unsigned long long size);

std::int32_t GetMaximumReservoirBits(void* encoder);
std::int32_t SumChannelElementBitCosts(void* channelOwner);
std::int32_t AdvanceReservoirForTarget(void* reservoir, std::int32_t targetDelta);

// The allocator must return zero-filled storage, matching the native calloc call.
void* InitializeBitReservoirState(
    void** outState,
    const BitReservoirInitialization& parameters,
    BitReservoirZeroedAllocate allocateZeroed,
    FrameAssemblyErrorFactory createError);

void BindRecoveredReservoirOperations(FrameAssemblyBindings& bindings);

}  // namespace catb::aac::recovered

#endif
