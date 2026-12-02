#include "aac_encoder_state.h"

#include "analysis_input.h"
#include "analysis_state.h"
#include "pam_element_state.h"
#include "pam_scalar_math.h"
#include "pam_state.h"
#include "pam_work_state.h"
#include "psychoacoustic_core.h"
#include "psychoacoustic_native_data.h"
#include "psychoacoustic_parameters.h"
#include "psychoacoustic_scalar_services.h"
#include "psychoacoustic_storage.h"
#include "tns_state.h"
#include "detail/portable_numeric.h"

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <new>
// #include <xmmintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {

struct OwnedAacEncoderState {
    alignas(16) unsigned char outer[0x168]{};
    alignas(16) unsigned char assembly[0xB8]{};
    BitstreamElementRecord records[8]{};
    const BitstreamElementRecord* recordPointers[8]{};
    BitstreamEncoderLayout layout{};
    std::int32_t sampleRate = 0;
    std::int32_t pamCpuSelector = 0;
    PsychoacousticConfigurationElement configurationElements[8]{};
    PsychoacousticSelectionInput selection{};
    AnalysisInputConfiguration inputConfiguration{};
    OwnedTnsChannelState* tnsOwners[8]{};
    void* channelMetadata[8]{};
    OwnedPsychoacousticConfiguration* configuration = nullptr;
    OwnedAnalysisInputChannel* inputOwners[8]{};
    AnalysisInputChannel* channels[8]{};
    OwnedAnalysisState* primaryAnalysis = nullptr;
    OwnedAnalysisState* secondaryAnalysis = nullptr;
    PsychoacousticParametersOwner parameters;
    PamModelInitializationParameters modelParameters{};
    OwnedPsychoacousticStorage* storage = nullptr;
    OwnedPamWorkState* work = nullptr;
    OwnedPsychoacousticCore* core = nullptr;
    OwnedPsychoacousticElementTools* tools = nullptr;
    OwnedPamState* pam = nullptr;
    OwnedBitstreamEncoderState* bitstream = nullptr;
};

namespace {

constexpr char kSource[] = "catb::aac::recovered::CreateOwnedAacEncoderState";
constexpr std::size_t kAlignment = 16;
constexpr std::int32_t kProfileWord = 2;
constexpr std::int32_t kFrameLength = 1024;
constexpr std::int32_t kUninitializedPamSelector = -1;
std::atomic<std::int32_t> gPamAuxiliarySelector{kUninitializedPamSelector};
unsigned char kHostAllocationFailure;

bool NativeProfileUsesPackedAuxiliary() noexcept
{
#if defined(_WIN32)
    // The captured native Windows getter input was zero.
    return false;
#elif defined(__linux__)
    // Wine 11's observed native getter input was nonzero.
    return true;
#else
    return false;
#endif
}

std::int32_t GetCachedPamAuxiliarySelector(
    const std::uint32_t callerHome0) noexcept
{
    const std::int32_t requested = callerHome0 == 0 ? 0 : 0x65;
    std::int32_t cached = gPamAuxiliarySelector.load();
    if (cached != kUninitializedPamSelector)
        return cached;

    std::int32_t expected = kUninitializedPamSelector;
    if (gPamAuxiliarySelector.compare_exchange_strong(expected, requested))
        return requested;
    return expected;
}

std::int32_t ResolvePamAuxiliarySelector(
    const AacAuxiliaryNumericalPolicy policy) noexcept
{
    std::uint32_t callerHome0 = 0;
    switch (policy) {
    case AacAuxiliaryNumericalPolicy::NativeProfile:
        callerHome0 = NativeProfileUsesPackedAuxiliary() ? 1u : 0u;
        break;
    case AacAuxiliaryNumericalPolicy::Scalar:
        callerHome0 = 0;
        break;
    case AacAuxiliaryNumericalPolicy::Packed:
        callerHome0 = 1;
        break;
    default:
        return kUninitializedPamSelector;
    }
    return GetCachedPamAuxiliarySelector(callerHome0);
}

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

std::int32_t SignedWord(std::uint32_t word) noexcept
{
    std::int32_t result;
    std::memcpy(&result, &word, sizeof(result));
    return result;
}

void* AllocateModelBytes(long long byteCount, void** error)
{
    *error = nullptr;
    if (byteCount < 0 || static_cast<unsigned long long>(byteCount) >
                             std::numeric_limits<std::size_t>::max()) {
        *error = &kHostAllocationFailure;
        return nullptr;
    }
    void* const result = ::operator new(static_cast<std::size_t>(byteCount),
                                        std::align_val_t{kAlignment}, std::nothrow);
    if (result == nullptr)
        *error = &kHostAllocationFailure;
    return result;
}

void* AllocateModelArray(long long count, unsigned long long elementSize,
                         void** error)
{
    *error = nullptr;
    if (count < 0 || (elementSize != 0 && static_cast<unsigned long long>(count) >
            static_cast<unsigned long long>(std::numeric_limits<long long>::max()) /
                elementSize)) {
        *error = &kHostAllocationFailure;
        return nullptr;
    }
    const auto bytes = static_cast<unsigned long long>(count) * elementSize;
    void* const result = AllocateModelBytes(static_cast<long long>(bytes), error);
    if (result != nullptr)
        std::memset(result, 0, static_cast<std::size_t>(bytes));
    return result;
}

void ReleaseModelAllocation(void* allocation)
{
    if (allocation != nullptr)
        ::operator delete(allocation, std::align_val_t{kAlignment});
}

void* PreserveHostAllocationError(const char*, int, const char*, void* error)
{
    // Private allocator failures are translated to the host's error object by
    // this constructor. They never escape as a fabricated native error object.
    return error;
}

PamModelInitializationServices NativeModelServices(const AacEncoderHostErrors& errors)
{
    return {
        GetNativePamModelStaticTables(), &AllocateModelBytes, &AllocateModelArray,
        &ReleaseModelAllocation, errors.createError, &PreserveHostAllocationError,
        &FindNativePamModelBandTable, &EvaluatePamPositiveDoubleLog10,
        &EvaluatePamFloatPowerSelectorZero, &EvaluatePamModelRounding};
}

void* Fail(OwnedAacEncoderState* owner, const AacEncoderHostErrors& errors,
           const char* message)
{
    DestroyOwnedAacEncoderState(owner);
    return errors.createError(kSource, 0, nullptr, "%s", message);
}

bool IsSupportedNativeQualityClass(const std::uint32_t value) noexcept
{
    return value == 0x20u || value == 0x40u || value == 0x60u;
}

const char* InvalidParameters(const BitstreamEncoderLayout& layout,
                              const AacEncoderStateParameters& parameters) noexcept
{
    const auto& config = parameters.psychoacoustics;
    const auto& bitstream = parameters.bitstream;
    if (parameters.auxiliaryNumericalPolicy !=
            AacAuxiliaryNumericalPolicy::NativeProfile &&
        parameters.auxiliaryNumericalPolicy != AacAuxiliaryNumericalPolicy::Scalar &&
        parameters.auxiliaryNumericalPolicy != AacAuxiliaryNumericalPolicy::Packed)
        return "invalid auxiliary numerical policy";
    if (layout.channelCount < 1 || layout.channelCount > 2 ||
        layout.elementCount < 1 || layout.elementCount > 2 || layout.elements == nullptr)
        return "unsupported channel/element count";
    if (parameters.analysisPowerAlignments == nullptr) {
        if (parameters.analysisPowerAlignmentCount != 0)
            return "missing measured analysis power alignment";
    } else if (parameters.analysisPowerAlignmentCount !=
                   static_cast<std::uint32_t>(layout.channelCount)) {
        return "measured analysis power alignment channel count mismatch";
    }
    if (config.frameLength != kFrameLength || bitstream.frameLength != kFrameLength ||
        config.sampleRate != static_cast<float>(bitstream.sampleRate) ||
        config.rawArgument8 != bitstream.wordOption ||
        !IsSupportedNativeQualityClass(config.rawArgument9) ||
        config.rawArgument10 < 2 || config.rawArgument11 != 0 ||
        bitstream.field358Value != 0 || bitstream.field4B0Value != kProfileWord ||
        bitstream.field0Value != 3 || bitstream.field0DCValue <= 0)
        return "configuration and bitstream arguments do not match the controlled native path";
    if (parameters.channelWords80 == nullptr || parameters.channelWordsA0 == nullptr)
        return "missing original per-channel initialization words";
    if (FindNativePamModelBandTable(kFrameLength, config.sampleRate, 0) == nullptr ||
        FindNativePamModelBandTable(kFrameLength, config.sampleRate, 2) == nullptr)
        return "unsupported captured sample rate";
    for (std::int32_t index = 0; index < layout.elementCount; ++index) {
        const auto* const record = layout.elements[index];
        if (record == nullptr || (record->type != 0 && record->type != 1 && record->type != 3))
            return "unsupported element type";
    }
    return nullptr;
}

}  // namespace

void DestroyOwnedAacEncoderState(OwnedAacEncoderState* owner) noexcept
{
    if (owner == nullptr)
        return;
    DestroyOwnedBitstreamEncoderState(owner->bitstream);
    DestroyOwnedPamState(owner->pam);
    DestroyOwnedPsychoacousticElementTools(owner->tools);
    DestroyOwnedPsychoacousticCore(owner->core);
    DestroyOwnedPamWorkState(owner->work);
    DestroyOwnedPsychoacousticStorage(owner->storage);
    owner->parameters.Release();
    DestroyOwnedAnalysisState(owner->secondaryAnalysis);
    DestroyOwnedAnalysisState(owner->primaryAnalysis);
    for (std::size_t index = 0; index < 8; ++index) {
        DestroyOwnedAnalysisInputChannel(owner->inputOwners[index]);
        DestroyOwnedTnsChannelState(owner->tnsOwners[index]);
    }
    DestroyOwnedPsychoacousticConfiguration(owner->configuration);
    delete owner;
}

void* CreateOwnedAacEncoderState(
    OwnedAacEncoderState** out,
    const BitstreamEncoderLayout& layout,
    const AacEncoderStateParameters& parameters,
    const AacEncoderHostErrors& errors)
{
    if (out == nullptr)
        return errors.createError(kSource, 0, nullptr, "null output pointer");
    if (const char* const invalid = InvalidParameters(layout, parameters))
        return errors.createError(kSource, 0, nullptr, "%s", invalid);
    auto* const owner = new (std::nothrow) OwnedAacEncoderState;
    if (owner == nullptr)
        return errors.createError(kSource, 0, nullptr, "out of memory");

    owner->layout = layout;
    owner->layout.elements = owner->recordPointers;
    for (std::int32_t index = 0; index < layout.elementCount; ++index) {
        std::memcpy(owner->records + index, layout.elements[index],
                    sizeof(BitstreamElementRecord));
        owner->recordPointers[index] = owner->records + index;
    }
    if (AssignPsychoacousticLayoutChannels(owner->layout) != 0)
        return Fail(owner, errors, "layout does not cover the declared channels");
    for (std::int32_t index = 0; index < layout.elementCount; ++index) {
        const auto* const record = owner->records + index;
        auto& element = owner->configurationElements[index];
        element.kind = static_cast<PsychoacousticConfigurationElementKind>(record->type);
        element.firstChannel = Read<std::uint32_t>(record, 8);
        element.secondChannel = record->type == 1 ? Read<std::uint32_t>(record, 12) : 0;

        // 3E4AC0 constructs exactly the channels requested by the source flags.
        // SCE uses +14; a CPE has independent +2C/+30 requests. LFE creates none.
        const std::uint32_t lanes = record->type == 1 ? 2u : (record->type == 0 ? 1u : 0u);
        for (std::uint32_t lane = 0; lane < lanes; ++lane) {
            const std::size_t flagOffset = record->type == 1 ? 0x2C + lane * 4 : 0x14;
            if (Read<std::uint32_t>(record, flagOffset) == 0)
                continue;
            const std::uint32_t channel = element.firstChannel + lane;
            const TnsChannelStateParameters tnsParameters = {
                parameters.psychoacoustics.sampleRate,
                SignedWord(parameters.psychoacoustics.rawArgument4),
                SignedWord(layout.word00), kProfileWord, kFrameLength,
                errors.createError};
            void* const error = CreateOwnedTnsChannelState(
                owner->tnsOwners + channel, tnsParameters);
            if (error != nullptr) {
                DestroyOwnedAacEncoderState(owner);
                return errors.reportError("psymain.c", 0x129, nullptr, error);
            }
            owner->channelMetadata[channel] =
                GetOwnedTnsChannelNativeView(owner->tnsOwners[channel]);
        }
    }
    owner->selection = {layout.word00, owner->configurationElements,
                        static_cast<std::uint32_t>(layout.elementCount)};
    auto configurationInput = parameters.psychoacoustics;
    configurationInput.selection = &owner->selection;
    configurationInput.channelCount = static_cast<std::uint32_t>(layout.channelCount);
    if (CreateOwnedPsychoacousticConfiguration(
            &owner->configuration, configurationInput) != 0)
        return Fail(owner, errors, "psychoacoustic configuration initialization failed");
    void* const configuration = GetNativePsychoacousticConfiguration(owner->configuration);
    void* const modelState = GetNativePsychoacousticParameters(owner->configuration);

    bool secondaryNeeded = false;
    for (std::int32_t index = 0; index < layout.elementCount; ++index) {
        const auto* const record = owner->records + index;
        const std::uint32_t first = Read<std::uint32_t>(record, 8);
        const std::uint32_t channelsInElement = record->type == 1 ? 2 : 1;
        const std::uint8_t extra = record->type == 1
            ? Read<std::uint8_t>(record, 0x28) : std::uint8_t{0};
        secondaryNeeded = secondaryNeeded || extra != 0;
        for (std::uint32_t lane = 0; lane < channelsInElement; ++lane) {
            const std::uint32_t channel = first + lane;
            const AnalysisInputChannelConfiguration inputConfig = {
                configurationInput.rawArgument4,
                static_cast<std::int32_t>(configurationInput.rawArgument9),
                static_cast<std::uint8_t>(record->type == 3), extra,
                parameters.analysisPowerAlignments != nullptr
                    ? parameters.analysisPowerAlignments[channel]
                    : AnalysisPowerAlignment{}};
            if (CreateOwnedAnalysisInputChannel(
                    owner->inputOwners + channel, inputConfig) != 0)
                return Fail(owner, errors, "analysis input allocation failed");
            owner->channels[channel] = GetOwnedAnalysisInputChannel(owner->inputOwners[channel]);
        }
    }
    if (CreateOwnedAnalysisState(&owner->primaryAnalysis,
                                 static_cast<std::uint32_t>(layout.channelCount)) != 0)
        return Fail(owner, errors, "primary analysis state initialization failed");
    if (secondaryNeeded && CreateOwnedAnalysisState(&owner->secondaryAnalysis,
            static_cast<std::uint32_t>(layout.channelCount)) != 0)
        return Fail(owner, errors, "secondary analysis state initialization failed");

    const PamModelInitializationParameters modelInput = {
        layout.channelCount, kFrameLength, configurationInput.sampleRate,
        static_cast<float>(configurationInput.rawArgument5),
        SignedWord(configurationInput.rawArgument4), parameters.modelOptions,
        &owner->inputConfiguration, configurationInput.rawArgument8,
        static_cast<std::int32_t>(configurationInput.rawArgument9),
        configurationInput.rawArgument11, configurationInput.rawArgument12,
        Read<float>(configuration, 0x198), SignedWord(configurationInput.rawArgument7)};
    owner->modelParameters = modelInput;
    const PamModelInitializationServices modelServices = NativeModelServices(errors);
    void* error = InitializeOwnedPsychoacousticParameters(
        owner->parameters, modelState, modelInput, modelServices);
    if (error != nullptr) {
        if (error == &kHostAllocationFailure)
            return Fail(owner, errors, "model array allocation failed");
        DestroyOwnedAacEncoderState(owner);
        return error;
    }
    const auto partitionCount = Read<std::int32_t>(modelState, 0x28);
    if (partitionCount < 1 || partitionCount > kPamPartitionCountLimit)
        return Fail(owner, errors, "model partition count exceeds the native scratch domain");

    PsychoacousticChannelSources sources[8]{};
    for (std::int32_t channel = 0; channel < layout.channelCount; ++channel) {
        sources[channel] = {owner->channels[channel]->plane1e0,
                            owner->channels[channel]->segmentPlanes};
    }
    if (CreateOwnedPsychoacousticStorage(&owner->storage, modelState, sources,
            static_cast<std::uint32_t>(layout.channelCount)) != 0)
        return Fail(owner, errors, "model workspace/block allocation failed");
    if (CreateOwnedPamWorkState(&owner->work, configuration, owner->channels,
            static_cast<std::uint32_t>(layout.channelCount)) != 0)
        return Fail(owner, errors, "side/work allocation failed");

    void* blocks[8]{};
    void* works[8]{};
    PamSidePayloadRecord* sides[8]{};
    for (std::int32_t channel = 0; channel < layout.channelCount; ++channel) {
        blocks[channel] = GetOwnedPsychoacousticBlockState(owner->storage, channel);
        works[channel] = GetOwnedPamWorkDescriptor(owner->work, channel);
        sides[channel] = GetOwnedPamSidePayload(owner->work, channel);
    }
    const PsychoacousticCoreResources coreResources = {
        &owner->layout, configuration, owner->channels, blocks, sides, works,
        owner->channelMetadata,
        GetOwnedAnalysisWindowState(owner->primaryAnalysis),
        GetOwnedAnalysisWindowState(owner->secondaryAnalysis), &owner->inputConfiguration,
        static_cast<std::int32_t>(configurationInput.rawArgument9), kProfileWord};
    if (CreateOwnedPsychoacousticCore(&owner->core, coreResources) != 0)
        return Fail(owner, errors, "core pair/routing allocation failed");
    auto* const core = GetOwnedPsychoacousticCoreNativeView(owner->core);
    const PsychoacousticElementToolParameters toolParameters = {
        configurationInput.rawArgument9, configurationInput.sampleRate, core,
        &owner->layout, static_cast<std::uint32_t>(kFrameLength), 0,
        configurationInput.rawArgument4, errors.createError, errors.reportError};
    error = CreateOwnedPsychoacousticElementTools(&owner->tools, toolParameters);
    if (error != nullptr) {
        DestroyOwnedAacEncoderState(owner);
        return error;
    }

    // Match the native process-wide lazy selector cache. The first owned state
    // resolves the profile; later encoders reuse the same cached branch.
    owner->pamCpuSelector =
        ResolvePamAuxiliarySelector(parameters.auxiliaryNumericalPolicy);
    PamOwnerElement pamElements[8]{};
    for (std::int32_t index = 0; index < layout.elementCount; ++index) {
        const auto* const record = owner->records + index;
        auto& element = pamElements[index];
        element.type = record->type;
        element.firstChannel = Read<std::int32_t>(record, 8);
        element.secondChannel = record->type == 1 ? Read<std::int32_t>(record, 12) : 0;
        element.firstGroup = Read<std::int32_t>(record, record->type == 1 ? 0x10 : 0x0C);
        element.secondGroup = record->type == 1 ? Read<std::int32_t>(record, 0x14) : 0;
    }
    const PamOwnerConfiguration pamConfiguration = {
        layout.channelCount, Read<std::uint32_t>(configuration),
        static_cast<std::uint32_t>(kFrameLength), configurationInput.rawArgument9,
        static_cast<std::uint32_t>(owner->pamCpuSelector > 0),
        pamElements, layout.elementCount};
    if (CreateOwnedPamState(&owner->pam, pamConfiguration) != 0)
        return Fail(owner, errors, "PAM owner initialization failed");
    error = CreateOwnedBitstreamEncoderState(
        &owner->bitstream, parameters.bitstream, owner->layout, errors.createError);
    if (error != nullptr) {
        DestroyOwnedAacEncoderState(owner);
        return error;
    }

    unsigned char* const outer = owner->outer;
    Write(outer, 0, core);
    Write(outer, 8, GetOwnedPamOwner(owner->pam));
    Write(outer, 0x10, GetOwnedPsychoacousticElementToolsNativeView(owner->tools));
    Write(outer, 0x18, GetOwnedBitstreamEncoderNativeView(owner->bitstream));
    Write(outer, 0x6C, layout.channelCount);
    std::int32_t lowFrequencyChannels = 0;
    for (std::int32_t index = 0; index < layout.elementCount; ++index)
        lowFrequencyChannels += owner->records[index].type == 3 ? 1 : 0;
    Write(outer, 0x70, layout.channelCount - lowFrequencyChannels);
    Write(outer, 0x74, std::uint32_t{0xFFFFFFFFU});
    Write(outer, 0x78, kFrameLength);
    for (std::int32_t channel = 0; channel < layout.channelCount; ++channel) {
        Write(outer, 0x80 + static_cast<std::size_t>(channel) * 4,
              parameters.channelWords80[channel]);
        Write(outer, 0xA0 + static_cast<std::size_t>(channel) * 4,
              parameters.channelWordsA0[channel]);
    }
    Write(outer, 0xDC, parameters.bitstream.field0DCValue);
    Write(outer, 0xE0, configurationInput.rawArgument4);
    Write(outer, 0xE4, Read<std::uint32_t>(GetOwnedBitstreamEncoderNativeView(owner->bitstream), 8));
    Write(outer, 0x110,
          static_cast<std::int32_t>(parameters.psychoacoustics.rawArgument9));
    Write(outer, 0x114, parameters.outerWord114);
    Write(outer, 0x118, configurationInput.rawArgument7);
    Write(outer, 0x11C, configurationInput.rawArgument10);
    Write(outer, 0x120, parameters.bitstream.wordOption);
    Write(outer, 0x124, parameters.bitstream.field124Value);
    const std::uint32_t product =
        static_cast<std::uint32_t>(parameters.bitstream.field0DCValue) * kFrameLength;
#if 0  // Retained original DIVSS/CVTTSS2SI construction.
    const __m128 ratio = _mm_div_ss(
        _mm_set_ss(static_cast<float>(SignedWord(product))),
        _mm_set_ss(configurationInput.sampleRate));
    const std::uint32_t limit =
        static_cast<std::uint32_t>(_mm_cvttss_si32(ratio) / 2);
#endif
    const float ratio = detail::DivideFloat32(
        static_cast<float>(SignedWord(product)), configurationInput.sampleRate);
    const std::uint32_t limit = static_cast<std::uint32_t>(
        detail::TruncateFloatToInt32(ratio) / 2);
    Write(outer, 0x128, parameters.outerWord128 < limit ? parameters.outerWord128 : limit);
    Write(outer, 0x12E, configurationInput.rawArgument12);
    Write(outer, 0x138, kProfileWord);
    Write(owner->assembly, 8, outer);
    owner->sampleRate = parameters.bitstream.sampleRate;
    *out = owner;
    return nullptr;
}

unsigned char* GetOwnedAacEncoderOuterView(OwnedAacEncoderState* owner) noexcept
{
    return owner == nullptr ? nullptr : owner->outer;
}

const unsigned char* GetOwnedAacEncoderOuterView(
    const OwnedAacEncoderState* owner) noexcept
{
    return owner == nullptr ? nullptr : owner->outer;
}

void* GetOwnedAacEncoderAssemblyView(OwnedAacEncoderState* owner) noexcept
{
    return owner == nullptr ? nullptr : owner->assembly;
}

void CompleteOwnedAacEncoderPacket(
    OwnedAacEncoderState* owner, const std::uint32_t packetBytes,
    const std::int32_t excludedBits, const AacEncoderHostErrors& errors)
{
    auto* const bitstream = GetOwnedBitstreamEncoderNativeView(owner->bitstream);
    const std::int32_t packetBits = SignedWord(packetBytes * 8u);
    UpdateBitstreamEncoderPacketStatisticsSelectorZero(
        bitstream, packetBits, excludedBits);
    const std::int32_t selector = Read<std::int32_t>(bitstream, 0x364);
    if (selector == 3)
        return;

    // 3EA430 scans every channel descriptor before selecting its rate-mode path.
    bool hasActiveBands = false;
    for (std::int32_t channel = 0; channel < owner->layout.channelCount; ++channel) {
        const void* const work = GetOwnedPamWorkDescriptor(owner->work, channel);
        hasActiveBands = hasActiveBands || Read<std::int32_t>(work, 0x5D0) > 0;
    }

    void* const modelState = GetNativePsychoacousticParameters(owner->configuration);
    const PamModelInitializationServices services = NativeModelServices(errors);
    switch (selector) {
    case 0:
        UpdatePamCbrTuningSelectorZero(
            modelState, bitstream, hasActiveBands, owner->modelParameters, services);
        break;
    case 1:
        UpdatePamCvbrTuningSelectorZero(
            modelState, bitstream, hasActiveBands, owner->modelParameters, services);
        break;
    case 2:
        UpdatePamAbrTuningSelectorZero(
            modelState, bitstream, hasActiveBands, owner->modelParameters, services);
        break;
    default:
        break;
    }
}

std::uint32_t GetOwnedAacEncoderOutputCapacityBytes(
    const OwnedAacEncoderState* owner) noexcept
{
    if (owner == nullptr)
        return 0;
    const auto capacity = static_cast<std::uint32_t>(
        GetOwnedBitstreamEncoderBitWriter(owner->bitstream)->chunkEnd);
    return ((capacity >> 5) + ((capacity & 31u) != 0 ? 1u : 0u)) * 4u;
}

std::int32_t GetOwnedAacEncoderPamCpuSelector(
    const OwnedAacEncoderState* owner) noexcept
{
    return owner == nullptr ? 0 : owner->pamCpuSelector;
}

std::uint32_t GetOwnedAacEncoderChannelCount(const OwnedAacEncoderState* owner) noexcept
{
    return owner == nullptr ? 0 : static_cast<std::uint32_t>(owner->layout.channelCount);
}

bool GetOwnedAacEncoderAdtsOutputEnabled(
    const OwnedAacEncoderState* owner) noexcept
{
    if (owner == nullptr || owner->bitstream == nullptr)
        return false;
    const unsigned char* const state =
        GetOwnedBitstreamEncoderNativeView(owner->bitstream);
    if (state == nullptr || state[0x488] == 0 || state[0x47C] == 0)
        return false;
    std::int32_t adtsFrameAssemblyDisabled = 0;
    std::memcpy(&adtsFrameAssemblyDisabled, state + 0x49C,
                sizeof(adtsFrameAssemblyDisabled));
    return adtsFrameAssemblyDisabled == 0;
}

std::int32_t GetOwnedAacEncoderSampleRate(const OwnedAacEncoderState* owner) noexcept
{
    return owner == nullptr ? 0 : owner->sampleRate;
}

}  // namespace catb::aac::recovered
