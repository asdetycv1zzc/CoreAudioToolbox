#include "psychoacoustic_frame.h"

#include "analysis_source_planes.h"
#include "psychoacoustic_model.h"
#include "psychoacoustic_output.h"

#include <cstddef>
#include <cstdint>
#include <cstring>

namespace catb::aac::recovered {
namespace {

template <typename T>
T Read(const void* base, std::size_t offset) noexcept
{
    T result;
    std::memcpy(&result, static_cast<const unsigned char*>(base) + offset,
                sizeof(result));
    return result;
}

}  // namespace

std::uint64_t ProcessPsychoacousticFrameSelectorZero(
    void* nativeCore, bool separateOutputs, std::int32_t processingMode) noexcept
{
    auto* const core = static_cast<unsigned char*>(nativeCore);
    const std::int32_t channelCount = Read<std::int32_t>(core, 0);
    if (channelCount <= 0)
        return 0;

    BuildAnalysisModelSourcePlanesSelectorZero(
        reinterpret_cast<AnalysisInputChannel* const*>(core + 0x10),
        static_cast<std::uint32_t>(channelCount),
        reinterpret_cast<const std::uint32_t*>(core + 0x190), separateOutputs);

    for (std::int32_t index = 0; index < Read<std::int32_t>(core, 0); ++index) {
        const std::size_t pointerOffset = static_cast<std::size_t>(index) * 8;
        const auto blockType = Read<std::int32_t>(core, 0x190 +
                                                       static_cast<std::size_t>(index) * 4);
        const void* const configuration = Read<const void*>(core, 8);
        void* const parameters = Read<void*>(configuration, 8);
        const std::uint64_t status = ComputePsychoacousticBlockValues(
            Read<void*>(core, 0x10 + pointerOffset), blockType,
            Read<std::uint32_t>(core, 4), parameters,
            Read<void*>(core, 0x90 + pointerOffset), processingMode);
        if (status != 0)
            return status;

        const std::size_t descriptorOffset = static_cast<std::size_t>(index) * 0x30;
        FinalizePsychoacousticChannelOutput(
            Read<void*>(core, 0x10 + pointerOffset),
            Read<void*>(core, 0x90 + pointerOffset), blockType, parameters,
            Read<const void*>(configuration, 0x30 + descriptorOffset),
            Read<const void*>(configuration, 0x38 + descriptorOffset),
            Read<const void*>(core, 0x50 + pointerOffset));
    }
    return 0;
}

}  // namespace catb::aac::recovered
