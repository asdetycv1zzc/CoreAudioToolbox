#include "aac_frame_processing.h"

#include "analysis_channel_processing.h"
#include "analysis_input.h"
#include "pam_element_state.h"
#include "pam_work_preparation.h"
#include "psychoacoustic_frame.h"
#include "psychoacoustic_pair_bridge.h"
#include "psychoacoustic_pam_bridge.h"
#include "tns_processing.h"
#include "detail/pam_storage.h"

#include <cstddef>
#include <cstdint>
#include <cstring>

namespace catb::aac::recovered {
namespace {

constexpr std::size_t kChannelCountOffset = 0x00;
constexpr std::size_t kFrameLengthOffset = 0x04;
constexpr std::size_t kConfigurationOffset = 0x08;
constexpr std::size_t kChannelsOffset = 0x10;
constexpr std::size_t kMetadataOffset = 0x50;
constexpr std::size_t kModelBlocksOffset = 0x90;
constexpr std::size_t kSideRecordsOffset = 0xD0;
constexpr std::size_t kWorkDescriptorsOffset = 0x110;
constexpr std::size_t kSequencesOffset = 0x190;
constexpr std::size_t kInputChannelFlagsOffset = 0x260;
constexpr std::size_t kGroupCountOffset = 0x1B0;
constexpr std::size_t kGroupKeysOffset = 0x1B4;
constexpr std::size_t kChannelKeysOffset = 0x1D4;
constexpr std::size_t kGroupChannelFlagsOffset = 0x1F4;
constexpr std::size_t kGroupCountsOffset = 0x1FC;
constexpr std::size_t kGroupChannelsOffset = 0x21C;
constexpr std::size_t kPairCountOffset = 0x23C;
constexpr std::size_t kPairsOffset = 0x240;
constexpr std::size_t kPrimaryAnalysisOffset = 0x268;
constexpr std::size_t kSecondaryAnalysisOffset = 0x270;
constexpr std::size_t kInputConfigurationOffset = 0x278;
constexpr std::size_t kProcessingModeOffset = 0x280;
constexpr std::size_t kProfileWordOffset = 0x290;
constexpr std::size_t kWorkActiveColumnsOffset = 0x5D0;
constexpr std::size_t kWorkEnabledOffset = 0x5B8;
constexpr std::size_t kPairCommonWindowOffset = 0x08;
constexpr std::size_t kMaximumChannels = 2;
constexpr std::size_t kMaximumPairs = 4;
constexpr char kSourceFile[] = "psymain.c";
constexpr char kFunctionName[] = "ProcessAacAnalysisFrameSelectorZero";

static_assert(sizeof(void*) == 8);

template <typename T>
T Read(const void* base, std::size_t offset = 0) noexcept
{
    T value{};
    std::memcpy(&value, static_cast<const unsigned char*>(base) + offset,
                sizeof(value));
    return value;
}

template <typename T>
void Write(void* base, std::size_t offset, T value) noexcept
{
    std::memcpy(static_cast<unsigned char*>(base) + offset, &value, sizeof(value));
}

void* ReportUnsupported(const AacFrameProcessingBindings& bindings,
                        const char* message) noexcept
{
    void* const error = bindings.createError(
        kSourceFile, 0, kFunctionName, "%s", message);
    return bindings.reportError(kSourceFile, 0, kFunctionName, error);
}

std::int32_t SignedDword(std::uint32_t bits) noexcept
{
    std::int32_t value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

const void* ReadChannelPointer(const void* core, std::size_t offset,
                               std::size_t channelIndex) noexcept
{
    return Read<const void*>(core, offset + channelIndex * sizeof(void*));
}

void* ReadMutableChannelPointer(void* core, std::size_t offset,
                                std::size_t channelIndex) noexcept
{
    return Read<void*>(core, offset + channelIndex * sizeof(void*));
}

const void* ChannelTnsPlan(const void* core, std::size_t channel,
                           std::int32_t sequence) noexcept
{
    const void* const configuration = Read<const void*>(core, kConfigurationOffset);
    return Read<const void*>(configuration,
        0x30 + channel * 0x30 + (sequence == 2 ? 8 : 0));
}

float* ChannelWorkSamples(void* core, std::size_t channel) noexcept
{
    return Read<float*>(ReadMutableChannelPointer(core, kWorkDescriptorsOffset, channel));
}

void ProcessTnsStagesSelectorZero(
    void* core, const PsychoacousticElementToolNativeState& toolState,
    std::int32_t channelCount, std::int32_t frameLength,
    std::int32_t processingMode, std::int32_t cpuSelector) noexcept
{
    // 3E2DC0 analyzes all requested channels before processing any element.
    for (std::int32_t channel = 0; channel < channelCount; ++channel) {
        const auto index = static_cast<std::size_t>(channel);
        void* const tns = ReadMutableChannelPointer(core, kMetadataOffset, index);
        if (tns == nullptr)
            continue;
        const auto sequence = Read<std::int32_t>(
            core, kSequencesOffset + index * sizeof(std::int32_t));
        const void* const parameters = Read<const void*>(tns, sequence == 2 ? 0x718 : 0x710);
        if (Read<std::uint8_t>(parameters, 0x44) == 0) {
            AnalyzeTnsChannel(
                tns, ChannelWorkSamples(core, index), ChannelTnsPlan(core, index, sequence),
                sequence, 4, frameLength, processingMode, cpuSelector);
        }
    }

    alignas(16) float savedSamples[kAnalysisInputSamples];
    for (std::int32_t elementIndex = 0; elementIndex < toolState.elementCount;
         ++elementIndex) {
        const auto* const element = static_cast<const unsigned char*>(toolState.elements) +
            static_cast<std::size_t>(elementIndex) * kPsychoacousticElementNativeRecordBytes;
        const auto type = Read<std::int32_t>(element);
        std::uint8_t rawFlag = 0;
        if (type == 0 || type == 2) {
            if (Read<std::int32_t>(element, 0x14) == 0)
                continue;
            const auto channel = static_cast<std::size_t>(Read<std::int32_t>(element, 8));
            void* const tns = ReadMutableChannelPointer(core, kMetadataOffset, channel);
            if (tns != nullptr) {
                const auto sequence = Read<std::int32_t>(
                    core, kSequencesOffset + channel * sizeof(std::int32_t));
                const void* const configuration = Read<const void*>(core, kConfigurationOffset);
                ProcessTnsChannelSelectorZero(
                    tns, nullptr, 0, 0, &rawFlag, ChannelWorkSamples(core, channel), nullptr,
                    ChannelTnsPlan(core, channel, sequence), sequence, frameLength,
                    Read<const void*>(configuration, 8));
            }
        } else if (type == 1 && Read<std::int32_t>(element, 0x2C) != 0 &&
                                   Read<std::int32_t>(element, 0x30) != 0) {
            const auto first = static_cast<std::size_t>(Read<std::int32_t>(element, 8));
            const auto second = static_cast<std::size_t>(Read<std::int32_t>(element, 12));
            void* const firstTns = ReadMutableChannelPointer(core, kMetadataOffset, first);
            if (firstTns != nullptr) {
                const auto sequence = Read<std::int32_t>(
                    core, kSequencesOffset + first * sizeof(std::int32_t));
                const void* const configuration = Read<const void*>(core, kConfigurationOffset);
                ProcessTnsChannelSelectorZero(
                    firstTns, ReadChannelPointer(core, kMetadataOffset, second),
                    1, 0, &rawFlag, ChannelWorkSamples(core, first), savedSamples,
                    ChannelTnsPlan(core, first, sequence), sequence, frameLength,
                    Read<const void*>(configuration, 8));
            }
            // The native second-channel gate reloads the first channel's slot.
            if (ReadChannelPointer(core, kMetadataOffset, first) != nullptr) {
                const auto sequence = Read<std::int32_t>(
                    core, kSequencesOffset + second * sizeof(std::int32_t));
                const void* const configuration = Read<const void*>(core, kConfigurationOffset);
                ProcessTnsChannelSelectorZero(
                    ReadMutableChannelPointer(core, kMetadataOffset, second),
                    ReadChannelPointer(core, kMetadataOffset, first),
                    0, 1, &rawFlag, ChannelWorkSamples(core, second), nullptr,
                    ChannelTnsPlan(core, second, sequence), sequence, frameLength,
                    Read<const void*>(configuration, 8));
            }
            if (rawFlag != 0) {
                std::memmove(ChannelWorkSamples(core, first), savedSamples,
                             static_cast<std::size_t>(frameLength) * sizeof(float));
                void* const tns = ReadMutableChannelPointer(core, kMetadataOffset, first);
                if (tns != nullptr) {
                    const auto sequence = Read<std::int32_t>(
                        core, kSequencesOffset + first * sizeof(std::int32_t));
                    const void* const configuration = Read<const void*>(core, kConfigurationOffset);
                    ProcessTnsChannelSelectorZero(
                        tns, ReadChannelPointer(core, kMetadataOffset, second),
                        0, 2, &rawFlag, ChannelWorkSamples(core, first), nullptr,
                        ChannelTnsPlan(core, first, sequence), sequence, frameLength,
                        Read<const void*>(configuration, 8));
                }
            }
        }
    }

    // The native 400BE0 loop runs before any squared model-source planes.
    for (std::int32_t channel = 0; channel < channelCount; ++channel) {
        const auto index = static_cast<std::size_t>(channel);
        void* const tns = ReadMutableChannelPointer(core, kMetadataOffset, index);
        if (tns != nullptr && Read<std::uint8_t>(tns) != 0) {
            ApplyTnsToAnalysisPlanesSelectorZero(
                ReadMutableChannelPointer(core, kChannelsOffset, index), tns,
                Read<std::int32_t>(core, kSequencesOffset + index * sizeof(std::int32_t)));
        }
    }
}

void UpdateTerminalFrameGroups(void* core, std::int32_t channelCount,
                               std::int32_t baseGroupCount) noexcept
{
    std::int32_t groupedChannelCount = 0;
    for (std::int32_t groupIndex = 0; groupIndex < baseGroupCount; ++groupIndex) {
        const std::size_t groupStart = static_cast<std::size_t>(groupedChannelCount);
        std::int32_t memberCount = 0;
        Write<std::int32_t>(core, kGroupCountsOffset + groupStart * sizeof(std::int32_t), 0);
        const std::int32_t groupKey = Read<std::int32_t>(
            core, kGroupKeysOffset + static_cast<std::size_t>(groupIndex) * sizeof(std::int32_t));
        for (std::int32_t channelIndex = 0; channelIndex < channelCount;
             ++channelIndex) {
            const std::size_t channelOffset = static_cast<std::size_t>(channelIndex);
            const void* const work = ReadChannelPointer(
                core, kWorkDescriptorsOffset, channelOffset);
            const bool active = Read<std::uint8_t>(work, kWorkEnabledOffset) != 0;
            const std::int32_t channelKey = Read<std::int32_t>(
                core, kChannelKeysOffset + channelOffset * sizeof(std::int32_t));
            const std::uint8_t groupFlag =
                Read<std::uint8_t>(core, kGroupChannelFlagsOffset + channelOffset);
            if (channelKey != groupKey || (groupFlag != 0 && !active))
                continue;
            Write<std::int32_t>(
                core, kGroupChannelsOffset + (groupStart +
                          static_cast<std::size_t>(memberCount)) * sizeof(std::int32_t),
                channelIndex);
            ++memberCount;
            Write<std::int32_t>(core, kGroupCountsOffset + groupStart * sizeof(std::int32_t),
                                memberCount);
        }
        groupedChannelCount += memberCount;
    }

    std::int32_t terminalGroupIndex = groupedChannelCount;
    for (std::int32_t channelIndex = 0; channelIndex < channelCount;
         ++channelIndex) {
        const std::size_t channelOffset = static_cast<std::size_t>(channelIndex);
        const void* const work = ReadChannelPointer(
            core, kWorkDescriptorsOffset, channelOffset);
        const bool active = Read<std::uint8_t>(work, kWorkEnabledOffset) != 0;
        const std::uint8_t groupFlag =
            Read<std::uint8_t>(core, kGroupChannelFlagsOffset + channelOffset);
        if (groupFlag == 0 || active)
            continue;
        Write<std::int32_t>(
            core, kGroupCountsOffset +
                      static_cast<std::size_t>(terminalGroupIndex) * sizeof(std::int32_t),
            1);
        Write<std::int32_t>(
            core, kGroupChannelsOffset +
                      static_cast<std::size_t>(terminalGroupIndex) * sizeof(std::int32_t),
            channelIndex);
        ++terminalGroupIndex;
    }
}

}  // namespace

void* ProcessAacAnalysisFrameSelectorZero(
    void* nativeCore, const void* nativeToolState, const float* planarPcm,
    std::uint8_t enableDecision, std::int32_t processingMode,
    std::uint32_t cutoff, const AacFrameProcessingBindings& bindings) noexcept
{
    if (nativeCore == nullptr || nativeToolState == nullptr || planarPcm == nullptr)
        return ReportUnsupported(bindings, "null frame input or native state");

    const std::int32_t channelCount = Read<std::int32_t>(nativeCore, kChannelCountOffset);
    const std::uint32_t frameLength = Read<std::uint32_t>(nativeCore, kFrameLengthOffset);
    const std::int32_t coreMode = Read<std::int32_t>(nativeCore, kProcessingModeOffset);
    const std::int32_t profileWord = Read<std::int32_t>(nativeCore, kProfileWordOffset);
    const std::int32_t pairCount = Read<std::int32_t>(nativeCore, kPairCountOffset);
    const std::int32_t baseGroupCount = Read<std::int32_t>(nativeCore, kGroupCountOffset);
    const auto* const toolState =
        static_cast<const PsychoacousticElementToolNativeState*>(nativeToolState);

    if (frameLength != kAnalysisInputSamples || channelCount < 1 ||
        channelCount > static_cast<std::int32_t>(kMaximumChannels) ||
        (processingMode != 0x20 && processingMode != 0x40 && processingMode != 0x60) ||
        coreMode != processingMode || profileWord != 2 ||
        cutoff < 2 || toolState->channelCount != static_cast<std::uint32_t>(channelCount) ||
        toolState->frameLength != static_cast<std::int32_t>(frameLength) ||
        toolState->elementCount < 1 || toolState->elementCount > channelCount ||
        toolState->elements == nullptr)
        return ReportUnsupported(bindings, "frame is outside the supported quality-class profile-2 domain");

    const auto* const configuration = Read<const void*>(nativeCore, kConfigurationOffset);
    const auto* const inputConfiguration = Read<const AnalysisInputConfiguration*>(
        nativeCore, kInputConfigurationOffset);
    auto* const primaryAnalysis = Read<AnalysisWindowState*>(
        nativeCore, kPrimaryAnalysisOffset);
    auto* const secondaryAnalysis = Read<AnalysisWindowState*>(
        nativeCore, kSecondaryAnalysisOffset);
    AnalysisInputChannel* channels[kMaximumChannels]{};
    std::uint32_t sequences[kMaximumChannels]{};
    std::uint8_t channelFlags[kMaximumChannels]{};
    const AnalysisInputPair* pairs[kMaximumPairs]{};
    for (std::int32_t channelIndex = 0; channelIndex < channelCount; ++channelIndex) {
        const std::size_t index = static_cast<std::size_t>(channelIndex);
        channels[index] = Read<AnalysisInputChannel*>(
            nativeCore, kChannelsOffset + index * sizeof(void*));
        sequences[index] = Read<std::uint32_t>(
            nativeCore, kSequencesOffset + index * sizeof(std::uint32_t));
        channelFlags[index] = Read<std::uint8_t>(
            nativeCore, kInputChannelFlagsOffset + index);
    }

    if (configuration == nullptr || inputConfiguration == nullptr ||
        primaryAnalysis == nullptr || pairCount < 0 ||
        pairCount > static_cast<std::int32_t>(kMaximumPairs) ||
        baseGroupCount < 0 || baseGroupCount > channelCount)
        return ReportUnsupported(bindings, "native core is missing required frame resources");

    for (std::int32_t channelIndex = 0; channelIndex < channelCount; ++channelIndex) {
        auto* const channel = channels[channelIndex];
        auto* const sideRecord = static_cast<PamSidePayloadRecord*>(
            ReadMutableChannelPointer(nativeCore, kSideRecordsOffset,
                                      static_cast<std::size_t>(channelIndex)));
        void* const modelBlock = ReadMutableChannelPointer(
            nativeCore, kModelBlocksOffset, static_cast<std::size_t>(channelIndex));
        void* const work = ReadMutableChannelPointer(
            nativeCore, kWorkDescriptorsOffset, static_cast<std::size_t>(channelIndex));
        if (channel == nullptr || sideRecord == nullptr || modelBlock == nullptr ||
            work == nullptr || Read<float*>(work) == nullptr ||
            sideRecord->configurationView !=
                static_cast<const unsigned char*>(configuration) + 8)
            return ReportUnsupported(bindings, "native channel resources are incomplete");
        if (channel->extraAnalysisBank != 0 && secondaryAnalysis == nullptr)
            return ReportUnsupported(bindings, "secondary analysis state is required");
    }
    for (std::int32_t pairIndex = 0; pairIndex < pairCount; ++pairIndex) {
        const void* const pair = ReadChannelPointer(
            nativeCore, kPairsOffset, static_cast<std::size_t>(pairIndex));
        if (pair == nullptr)
            return ReportUnsupported(bindings, "native pair table is incomplete");
        pairs[pairIndex] = &static_cast<const detail::PamChannelPairStorage*>(pair)->channels;
        const auto first = Read<std::int32_t>(pair);
        const auto second = Read<std::int32_t>(pair, sizeof(std::int32_t));
        if (first < 0 || second < 0 || first >= channelCount || second >= channelCount)
            return ReportUnsupported(bindings, "native pair channel index is invalid");
    }

    (void)ProcessAnalysisInputFrames(
        channels, channelCount, frameLength, planarPcm, enableDecision,
        inputConfiguration, processingMode, pairs, pairCount, sequences, channelFlags,
        bindings.pamCpuSelector);
    for (std::int32_t channelIndex = 0; channelIndex < channelCount; ++channelIndex) {
        Write<std::uint32_t>(nativeCore,
                             kSequencesOffset + static_cast<std::size_t>(channelIndex) *
                                                   sizeof(std::uint32_t),
                             sequences[channelIndex]);
    }

    const bool separateOutputs =
        channels[0]->transformed != channels[0]->alternateTransformed;
    std::uint8_t extraAnalysisUsed[8]{};
    if (processingMode == 0x60) {
        const std::int32_t status = AnalyzeInputChannelBuffersWithShapeSearchSelectorZero(
            channels, static_cast<std::uint32_t>(channelCount), sequences,
            channelFlags, primaryAnalysis, secondaryAnalysis, extraAnalysisUsed,
            bindings.pamCpuSelector);
        if (status != 0)
            return ReportUnsupported(
                bindings, "class-0x60 analysis/window-search state is unsupported");
    } else {
        AnalyzeInputChannelBuffersSelectorZero(
            channels, static_cast<std::uint32_t>(channelCount), sequences, channelFlags,
            primaryAnalysis, secondaryAnalysis, extraAnalysisUsed,
            bindings.pamCpuSelector);
    }

    for (std::int32_t channelIndex = 0; channelIndex < channelCount; ++channelIndex) {
        if (sequences[channelIndex] > 3 || channels[channelIndex]->currentShape > 1)
            return ReportUnsupported(bindings, "analysis produced an unsupported window state");
    }

    ProcessTnsStagesSelectorZero(
        nativeCore, *toolState, channelCount, static_cast<std::int32_t>(frameLength),
        processingMode, bindings.pamCpuSelector);

    const std::uint64_t modelStatus = ProcessPsychoacousticFrameSelectorZero(
        nativeCore, separateOutputs, processingMode);
    if (modelStatus != 0)
        return reinterpret_cast<void*>(static_cast<std::uintptr_t>(modelStatus));

    const auto* const configurationBytes =
        static_cast<const unsigned char*>(configuration);
    const PamSidePayloadScales sideScales{2.0f, 1.0f};
    for (std::int32_t channelIndex = 0; channelIndex < channelCount; ++channelIndex) {
        const std::size_t index = static_cast<std::size_t>(channelIndex);
        auto* const work = ReadMutableChannelPointer(nativeCore, kWorkDescriptorsOffset, index);
        auto* const modelBlock = ReadMutableChannelPointer(nativeCore, kModelBlocksOffset, index);
        auto* const sideRecord = static_cast<PamSidePayloadRecord*>(
            ReadMutableChannelPointer(nativeCore, kSideRecordsOffset, index));
        float* const workSamples = Read<float*>(work);
        float* const modelValues = reinterpret_cast<float*>(
            static_cast<unsigned char*>(modelBlock) + 0x7EC);
        const void* const elementConfiguration = configurationBytes + 0x10 + index * 0x30;
        PreparePamSidePayloadSelectorZero(
            workSamples, modelValues, sideRecord, elementConfiguration,
            static_cast<std::int32_t>(sequences[index]), 1,
            bindings.pamCpuSelector > 0 ? PamSegmentSumKernel::fourLane
                                         : PamSegmentSumKernel::scalar,
            sideScales);
    }

    UpdatePsychoacousticPairGroups(nativeCore, nativeToolState);

    for (std::int32_t channelIndex = 0; channelIndex < channelCount; ++channelIndex) {
        const std::size_t index = static_cast<std::size_t>(channelIndex);
        void* const work = ReadMutableChannelPointer(nativeCore, kWorkDescriptorsOffset, index);
        auto* const channel = channels[index];
        const void* const sideRecord = ReadChannelPointer(nativeCore, kSideRecordsOffset, index);
        const void* const metadata = ReadChannelPointer(nativeCore, kMetadataOffset, index);
        (void)PreparePamWorkDescriptor(
            work, configuration, 0, channel, sideRecord,
            static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(metadata)),
            static_cast<std::int32_t>(sequences[index]), 0, extraAnalysisUsed[index]);
    }

    void* const pairError = UpdatePsychoacousticPairModelOutputs(
        nativeCore, nativeToolState, bindings.createError, bindings.reportError,
        bindings.pamCpuSelector);
    if (pairError != nullptr)
        return pairError;

    for (std::int32_t channelIndex = 0; channelIndex < channelCount; ++channelIndex) {
        const std::size_t index = static_cast<std::size_t>(channelIndex);
        const auto sequence = sequences[index];
        const void* shortDescriptor = nullptr;
        if (sequence == 2) {
            const auto* const sideRecord = static_cast<const PamSidePayloadRecord*>(
                ReadChannelPointer(nativeCore, kSideRecordsOffset, index));
            const void* const descriptorRow = Read<const void*>(
                sideRecord->configurationView, 0x30 + index * 0x30);
            if (descriptorRow == nullptr)
                return ReportUnsupported(bindings, "short-window descriptor is unavailable");
            shortDescriptor = Read<const void*>(descriptorRow);
            if (shortDescriptor == nullptr)
                return ReportUnsupported(bindings, "short-window descriptor is incomplete");
        }
        (void)FinalizePamWorkDescriptor(
            ReadMutableChannelPointer(nativeCore, kWorkDescriptorsOffset, index),
            static_cast<const std::uint16_t*>(shortDescriptor));
    }

    for (std::int32_t pairIndex = 0; pairIndex < pairCount; ++pairIndex) {
        const void* const pair = ReadChannelPointer(
            nativeCore, kPairsOffset, static_cast<std::size_t>(pairIndex));
        if (Read<std::uint8_t>(pair, kPairCommonWindowOffset) == 0)
            continue;
        const auto first = Read<std::int32_t>(pair);
        const auto second = Read<std::int32_t>(pair, sizeof(std::int32_t));
        FinalizePamCommonWindowWorkPair(
            ReadMutableChannelPointer(nativeCore, kWorkDescriptorsOffset,
                                      static_cast<std::size_t>(first)),
            ReadMutableChannelPointer(nativeCore, kWorkDescriptorsOffset,
                                      static_cast<std::size_t>(second)));
    }

    for (std::int32_t channelIndex = 0; channelIndex < channelCount; ++channelIndex) {
        const std::size_t index = static_cast<std::size_t>(channelIndex);
        void* const work = ReadMutableChannelPointer(nativeCore, kWorkDescriptorsOffset, index);
        void* const metadata = ReadMutableChannelPointer(nativeCore, kMetadataOffset, index);
        if (metadata != nullptr &&
            Read<std::int32_t>(work, kWorkActiveColumnsOffset) == 0)
            Write<std::uint8_t>(metadata, 0, 0);
    }

    UpdateTerminalFrameGroups(nativeCore, channelCount, baseGroupCount);
    return nullptr;
}

}  // namespace catb::aac::recovered
