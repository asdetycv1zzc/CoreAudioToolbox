#include "aac_encoder_configuration.h"
#include "aac_rate_control.h"
#include "detail/portable_numeric.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
// #include <xmmintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(void*) == 8, "AAC configuration mapping requires x64");
static_assert(sizeof(std::int32_t) == 4);

constexpr std::size_t kDescriptorBytes = 0x40;
constexpr std::size_t kInformationBytes = 0x2C;
constexpr std::int32_t kMaximumMappedChannels = 2;
constexpr std::int32_t kMaximumMappedElements = 2;

std::int32_t normalizeLayoutSelector(
    std::uint32_t& word, const std::int32_t channelCount) noexcept
{
    if (word == kAacLcMonoLayoutTag) {
        if (channelCount != 1)
            return -6;
        word = 0;
        return 0;
    }
    if (word == kAacLcStereoLayoutTag) {
        if (channelCount != 2)
            return -6;
        word = 1;
        return 0;
    }
    return word <= 11u ? 0 : -6;
}

// Original 0x1803D4320 uses CVTTSS2SI, including its indefinite result for
// NaN and out-of-range inputs. The owned-state constructor rejects unsupported
// rates later; mapping does not substitute or normalize them.
// Original CVTTSS2SI implementation, kept disabled for comparison:
#if 0
std::int32_t truncateSampleRateSse(const float value) noexcept
{
    return _mm_cvttss_si32(_mm_set_ss(value));
}
#endif
std::int32_t truncateSampleRate(const float value) noexcept
{
    // Retained CVTTSS2SI behavior via the portable scalar conversion.
    return detail::TruncateFloatToInt32(value);
}

template <typename T>
T load(const void* const base, const std::size_t offset) noexcept
{
    T value{};
    std::memcpy(&value, static_cast<const std::uint8_t*>(base) + offset,
                sizeof(value));
    return value;
}

template <typename T>
void store(void* const base, const std::size_t offset, const T value) noexcept
{
    std::memcpy(static_cast<std::uint8_t*>(base) + offset, &value,
                sizeof(value));
}

}  // namespace

bool BuildDefaultAacLcElementLayout(
    const std::uint32_t channelCount,
    const std::uint32_t layoutWord0c,
    const bool requestTnsChannel0,
    const bool requestTnsChannel1,
    BitstreamElementRecord* const record,
    const BitstreamElementRecord** const elementPointer,
    BitstreamEncoderLayout* const layout) noexcept
{
    if ((channelCount != 1 && channelCount != 2) || record == nullptr ||
        elementPointer == nullptr || layout == nullptr ||
        (channelCount == 1 && requestTnsChannel1))
        return false;

    BitstreamElementRecord candidate{};
    candidate.type = channelCount == 1 ? 0 : 1;
    store<std::uint32_t>(&candidate, 8, 0);
    if (channelCount == 1) {
        store<std::uint32_t>(&candidate, 0x14, requestTnsChannel0 ? 1u : 0u);
    } else {
        store<std::uint32_t>(&candidate, 12, 1);
        store<std::uint32_t>(&candidate, 0x2c, requestTnsChannel0 ? 1u : 0u);
        store<std::uint32_t>(&candidate, 0x30, requestTnsChannel1 ? 1u : 0u);
    }

    *record = candidate;
    *elementPointer = record;
    *layout = {channelCount - 1, static_cast<std::int32_t>(channelCount), 1,
               layoutWord0c, elementPointer};
    return true;
}

bool BuildNativeQaacAacLcElementLayout(
    const std::uint32_t channelCount,
    const std::uint32_t layoutWord0c,
    const std::uint32_t perChannelBitsPerSecond,
    const std::uint32_t nativeCodecQuality,
    BitstreamElementRecord* const record,
    const BitstreamElementRecord** const elementPointer,
    BitstreamEncoderLayout* const layout) noexcept
{
    // 3DB7E0 uses unsigned bitrate comparison and signed quality comparison.
    const bool tns = perChannelBitsPerSecond > 12000u;
    if (!BuildDefaultAacLcElementLayout(channelCount, layoutWord0c, tns,
            channelCount == 2 && tns, record, elementPointer, layout))
        return false;
    if (channelCount == 2) {
        // 3EDAF0 stereo case at 3EDE5D..3EDE8F, after the channel numbers
        // assigned by InitializePsyMainState are projected into +8/+C.
        store<std::uint32_t>(record, 0x1c, 1u);
        store<std::uint32_t>(record, 0x20, 2u);
        store<std::uint32_t>(record, 0x24, 1u);
        store<std::uint32_t>(record, 0x28,
            static_cast<std::int32_t>(nativeCodecQuality) >= 64 ? 1u : 0u);
    }
    return true;
}

std::int32_t MapAacEncoderConfiguration(
    const AacEncoderConfigurationView& view,
    AacEncoderConfigurationMapping* const out) noexcept
{
    if (out == nullptr)
        return -8;
    *out = {};
    if (view.configuration == nullptr ||
        view.configurationBytes < kDescriptorBytes ||
        view.informationBytes < kInformationBytes)
        return -6;

    const auto* const configuration =
        static_cast<const std::uint8_t*>(view.configuration);
    const void* const rawInformation = load<const void*>(configuration, 0x00);
    if (rawInformation == nullptr)
        return -6;
    const auto* const information =
        static_cast<const std::uint8_t*>(rawInformation);

    AacEncoderConfigurationMapping mapping{};
    mapping.layoutWord00 = load<std::uint32_t>(configuration, 0x28);
    mapping.channelCount = load<std::int32_t>(configuration, 0x2C);
    mapping.elementCount = load<std::int32_t>(configuration, 0x30);
    mapping.layoutWord0c = load<std::uint32_t>(configuration, 0x34);
    if (mapping.channelCount < 1 ||
        mapping.channelCount > kMaximumMappedChannels ||
        mapping.elementCount < 1 ||
        mapping.elementCount > kMaximumMappedElements ||
        normalizeLayoutSelector(mapping.layoutWord00, mapping.channelCount) != 0)
        return -6;

    const void* const rawElementTable = load<const void*>(configuration, 0x38);
    if (rawElementTable == nullptr)
        return -6;
    for (std::int32_t index = 0; index < mapping.elementCount; ++index) {
        const auto* const elementTable =
            static_cast<const std::uint8_t*>(rawElementTable);
        const void* const rawElement = load<const void*>(
            elementTable, static_cast<std::size_t>(index) * sizeof(void*));
        if (rawElement == nullptr)
            return -6;
        mapping.elementPointers[index] =
            static_cast<const BitstreamElementRecord*>(rawElement);
    }

    const float sourceSampleRate = load<float>(configuration, 0x08);
    const std::int32_t sampleRate = truncateSampleRate(sourceSampleRate);
    const std::int32_t frameLength = load<std::int32_t>(information, 0x1C);
    const std::int32_t field0DCValue =
        load<std::int32_t>(configuration, 0x0C);
    const std::uint32_t bitRate = load<std::uint32_t>(configuration, 0x10);
    const std::int32_t field4B0Value =
        load<std::int32_t>(configuration, 0x18);
    const std::uint32_t informationMode =
        load<std::uint32_t>(information, 0x00);

    mapping.psychoacoustics = {
        frameLength,
        static_cast<float>(sampleRate),
        bitRate,
        view.integerOptionC,
        nullptr,
        view.integerOptionE,
        view.shortOption,
        load<std::uint32_t>(information, 0x0C),
        view.integerOptionD,
        0,
        configuration[0x26],
        static_cast<std::uint32_t>(mapping.channelCount),
    };
    mapping.modelOptions = view.opaqueOption;
    mapping.bitstream = {
        sampleRate,
        field0DCValue,
        frameLength,
        0,  // Native masks the high DWORD of this argument before the call.
        view.shortOption,
        field4B0Value,
        3,
        static_cast<std::uint8_t>(informationMode == 1u),
        view.integerOptionA,
    };
    mapping.outerWord114 = static_cast<std::uint16_t>(
        load<std::int16_t>(configuration, 0x24));
    mapping.outerWord128 = view.integerOptionB;

    // Original 0x1803D4320's scalar tail stores index[i] first and count[i]
    // second; the downstream +0x80/+0xA0 copies preserve that direction.
    for (std::int32_t index = 0; index < mapping.channelCount; ++index) {
        mapping.channelWords80[index] = index;
        mapping.channelWordsA0[index] = mapping.channelCount;
    }

    // The wrapper forwards these three words, but 0x1803D3830 does not read
    // them. The recovered owned path separately requires its profile flag 0.
    mapping.unusedCreateStateOption10 =
        load<std::uint32_t>(information, 0x20);
    mapping.unusedCreateStateOption19 = load<std::uint8_t>(information, 0x24);
    mapping.unusedCreateStateOption20 =
        load<std::uint32_t>(information, 0x28);

    *out = mapping;
    return 0;
}

BitstreamEncoderLayout MakeMappedAacEncoderLayout(
    const AacEncoderConfigurationMapping& mapping) noexcept
{
    return {mapping.layoutWord00, mapping.channelCount, mapping.elementCount,
            mapping.layoutWord0c, mapping.elementPointers};
}

AacEncoderStateParameters MakeMappedAacEncoderStateParameters(
    const AacEncoderConfigurationMapping& mapping) noexcept
{
    return {mapping.psychoacoustics, mapping.modelOptions, mapping.bitstream,
            mapping.outerWord114, mapping.outerWord128,
            mapping.channelWords80, mapping.channelWordsA0};
}

namespace {

void* createOwnedAacEncoderFromConfiguration(
    OwnedAacEncoderState** const out,
    const void* const nativeConfiguration,
    const OriginalInitializationOptions& options,
    const AacRateControlSettings* const rateControl,
    const AacRateControlRequest* const rateControlRequest,
    const std::int32_t* const frameBudgetTargetBitsPerSecond,
    const bool allowVariableRateControl,
    const AacEncoderHostErrors& errors,
    const AacEncoderConfigurationMapping* preMappedConfiguration = nullptr)
{
    const char* const source = rateControlRequest != nullptr
        ? (allowVariableRateControl
               ? "catb::aac::recovered::CreateOwnedAacEncoderFromConfigurationWithRateControlRequest"
               : "catb::aac::recovered::CreateOwnedAacEncoderFromConfigurationWithFixedRateRequest")
        : (rateControl != nullptr
               ? (allowVariableRateControl
                      ? "catb::aac::recovered::CreateOwnedAacEncoderFromConfigurationWithRateControl"
                      : "catb::aac::recovered::CreateOwnedAacEncoderFromConfigurationWithFixedRateControl")
               : "catb::aac::recovered::CreateOwnedAacEncoderFromConfiguration");
    if (nativeConfiguration == nullptr) {
        if (out != nullptr)
            *out = nullptr;
        return errors.createError(source, 0x190, nullptr,
                                  "invalid procedure parameters");
    }
    if (frameBudgetTargetBitsPerSecond != nullptr &&
        *frameBudgetTargetBitsPerSecond <= 0) {
        if (out != nullptr)
            *out = nullptr;
        return errors.createError(source, 0, nullptr,
                                  "unsupported fixed-rate AAC settings");
    }

    AacRateControlSettings resolvedSettings{};
    const AacRateControlSettings* settings = rateControl;
    if (rateControlRequest != nullptr) {
        if ((!allowVariableRateControl &&
             rateControlRequest->mode == AacBitRateControlMode::Variable) ||
            !ResolveAacRateControlSettings(*rateControlRequest,
                                           &resolvedSettings)) {
            if (out != nullptr)
                *out = nullptr;
            return errors.createError(
                source, 0, nullptr,
                allowVariableRateControl ? "invalid AAC rate-control request"
                                         : "invalid fixed-rate AAC request");
        }
        settings = &resolvedSettings;
    }
    if ((settings != nullptr && !allowVariableRateControl &&
         settings->mode == AacBitRateControlMode::Variable) ||
        (settings != nullptr && frameBudgetTargetBitsPerSecond != nullptr &&
         settings->mode == AacBitRateControlMode::Variable)) {
        if (out != nullptr)
            *out = nullptr;
        return errors.createError(source, 0, nullptr,
                                  "unsupported fixed-rate AAC settings");
    }

    AacEncoderConfigurationMapping localMapping{};
    if (preMappedConfiguration == nullptr) {
        const AacEncoderConfigurationView view = {
            nativeConfiguration,
            kDescriptorBytes,
            kInformationBytes,
            options.shortOption,
            options.integerOptionA,
            options.integerOptionB,
            options.integerOptionC,
            options.integerOptionD,
            options.integerOptionE,
            options.opaqueOption,
        };
        if (MapAacEncoderConfiguration(view, &localMapping) != 0) {
            if (out != nullptr)
                *out = nullptr;
            return errors.createError(source, 0, nullptr,
                                      "unsupported original AAC configuration");
        }
        preMappedConfiguration = &localMapping;
    }
    const AacEncoderConfigurationMapping& mapping = *preMappedConfiguration;

    if (rateControlRequest != nullptr) {
        const bool usesBitsPerSample =
            rateControlRequest->mode != AacBitRateControlMode::Variable &&
            rateControlRequest->value > 0.0 && rateControlRequest->value < 8.0;
        if (rateControlRequest->channelCount !=
                static_cast<std::uint32_t>(mapping.channelCount) ||
            (usesBitsPerSample && rateControlRequest->sampleRate !=
                static_cast<double>(mapping.bitstream.sampleRate))) {
            if (out != nullptr)
                *out = nullptr;
            return errors.createError(
                source, 0, nullptr,
                allowVariableRateControl ? "invalid AAC rate-control request"
                                         : "invalid fixed-rate AAC request");
        }
    }

    const BitstreamEncoderLayout layout = MakeMappedAacEncoderLayout(mapping);
    AacEncoderStateParameters parameters =
        MakeMappedAacEncoderStateParameters(mapping);
    if (settings != nullptr) {
        const bool applied = frameBudgetTargetBitsPerSecond == nullptr
            ? ApplyAacRateControlSettingsToEncoderState(*settings, &parameters)
            : ApplyAacRateControlSettingsToEncoderState(
                  *settings, *frameBudgetTargetBitsPerSecond, &parameters);
        if (!applied) {
            if (out != nullptr)
                *out = nullptr;
            return errors.createError(
                source, 0, nullptr,
                allowVariableRateControl ? "unsupported AAC rate-control settings"
                                         : "unsupported fixed-rate AAC settings");
        }
    }

    void* const error = CreateOwnedAacEncoderState(
        out, layout, parameters, errors);
    if (error != nullptr && out != nullptr)
        *out = nullptr;
    return error;
}

void* createOwnedAacEncoderFromQaacRateControlRequest(
    OwnedAacEncoderState** const out,
    const void* const nativeConfiguration,
    const OriginalInitializationOptions& options,
    const QaacRateControlRequest& request,
    const std::int32_t* const frameBudgetTargetBitsPerSecond,
    const char* const source,
    const AacEncoderHostErrors& errors,
    const bool useCapturedBitRates)
{
    if (nativeConfiguration == nullptr) {
        if (out != nullptr)
            *out = nullptr;
        return errors.createError(source, 0x190, nullptr,
                                  "invalid procedure parameters");
    }
    if (frameBudgetTargetBitsPerSecond != nullptr &&
        *frameBudgetTargetBitsPerSecond <= 0) {
        if (out != nullptr)
            *out = nullptr;
        return errors.createError(source, 0, nullptr,
                                  "unsupported fixed-rate AAC settings");
    }

    const AacEncoderConfigurationView view = {
        nativeConfiguration, kDescriptorBytes, kInformationBytes,
        options.shortOption, options.integerOptionA, options.integerOptionB,
        options.integerOptionC, options.integerOptionD, options.integerOptionE,
        options.opaqueOption};
    AacEncoderConfigurationMapping mapping{};
    if (MapAacEncoderConfiguration(view, &mapping) != 0) {
        if (out != nullptr)
            *out = nullptr;
        return errors.createError(source, 0, nullptr,
                                  "unsupported original AAC configuration");
    }

    AacRateControlSettings settings{};
    const bool resolved = useCapturedBitRates
        ? ResolveCapturedQaacRateControlSettings(
              request.mode, request.value, request.codecQualityOption,
              static_cast<double>(mapping.bitstream.sampleRate),
              static_cast<std::uint32_t>(mapping.channelCount), &settings)
        : ResolveQaacRateControlSettings(
              request.mode, request.value, request.codecQualityOption,
              static_cast<double>(mapping.bitstream.sampleRate),
              static_cast<std::uint32_t>(mapping.channelCount),
              request.availableBitRates, request.availableBitRateCount,
              &settings);
    if (!resolved) {
        if (out != nullptr)
            *out = nullptr;
        return errors.createError(source, 0, nullptr,
                                  "invalid QAAC rate-control request");
    }

    return createOwnedAacEncoderFromConfiguration(
        out, nativeConfiguration, options, &settings, nullptr,
        frameBudgetTargetBitsPerSecond, frameBudgetTargetBitsPerSecond == nullptr,
        errors, &mapping);
}

void* createOwnedAacEncoderFromConfigurationAtTvbrRate(
    OwnedAacEncoderState** const out,
    const void* const nativeConfiguration,
    const OriginalInitializationOptions& options,
    const AacRateControlSettings& settings,
    AacTvbrConfiguration* const selectedConfiguration,
    const AacEncoderHostErrors& errors)
{
    static constexpr char source[] =
        "catb::aac::recovered::CreateOwnedAacEncoderFromConfigurationWithTvbrSampleRate";
    if (out != nullptr)
        *out = nullptr;
    if (selectedConfiguration != nullptr)
        *selectedConfiguration = {};
    if (nativeConfiguration == nullptr || selectedConfiguration == nullptr) {
        return errors.createError(source, 0, nullptr,
                                  "invalid TVBR configuration output or input");
    }

    const AacEncoderConfigurationView view = {
        nativeConfiguration, kDescriptorBytes, kInformationBytes,
        options.shortOption, options.integerOptionA, options.integerOptionB,
        options.integerOptionC, options.integerOptionD, options.integerOptionE,
        options.opaqueOption};
    AacEncoderConfigurationMapping sourceMapping{};
    if (MapAacEncoderConfiguration(view, &sourceMapping) != 0) {
        return errors.createError(source, 0, nullptr,
                                  "unsupported original AAC configuration");
    }
    AacTvbrConfiguration selection{};
    if (!ResolveAacDefaultTvbrConfiguration(
            settings, sourceMapping.bitstream.sampleRate,
            static_cast<std::uint32_t>(sourceMapping.channelCount),
            &selection)) {
        return errors.createError(source, 0, nullptr,
                                  "unsupported AAC TVBR sample-rate selection");
    }

    AacEncoderConfigurationMapping outputMapping = sourceMapping;
    outputMapping.bitstream.sampleRate = selection.sampleRate;
    outputMapping.psychoacoustics.sampleRate =
        static_cast<float>(selection.sampleRate);

    AacTvbrConfiguration outputRateSelection{};
    if (!ResolveAacDefaultTvbrConfiguration(
            settings, selection.sampleRate,
            static_cast<std::uint32_t>(outputMapping.channelCount),
            &outputRateSelection) ||
        outputRateSelection.sampleRate != selection.sampleRate ||
        outputRateSelection.targetBitsPerSecond != selection.targetBitsPerSecond ||
        outputRateSelection.perChannelTargetBitsPerSecond !=
            selection.perChannelTargetBitsPerSecond ||
        outputRateSelection.adjustedQuality != selection.adjustedQuality) {
        return errors.createError(source, 0, nullptr,
                                  "TVBR target does not stabilize at selected sample rate");
    }

    void* const error = createOwnedAacEncoderFromConfiguration(
        out, nativeConfiguration, options, &settings, nullptr, nullptr, true,
        errors, &outputMapping);
    if (error == nullptr)
        *selectedConfiguration = selection;
    return error;
}

}  // namespace

void* CreateOwnedAacEncoderFromConfiguration(
    OwnedAacEncoderState** const out,
    const void* const nativeConfiguration,
    const OriginalInitializationOptions& options,
    const AacEncoderHostErrors& errors)
{
    return createOwnedAacEncoderFromConfiguration(
        out, nativeConfiguration, options, nullptr, nullptr, nullptr, false, errors);
}

void* CreateOwnedAacEncoderFromConfigurationWithFixedRateControl(
    OwnedAacEncoderState** const out,
    const void* const nativeConfiguration,
    const OriginalInitializationOptions& options,
    const AacRateControlSettings& rateControl,
    const AacEncoderHostErrors& errors)
{
    return createOwnedAacEncoderFromConfiguration(
        out, nativeConfiguration, options, &rateControl, nullptr, nullptr, false, errors);
}

void* CreateOwnedAacEncoderFromConfigurationWithFixedRateControl(
    OwnedAacEncoderState** const out,
    const void* const nativeConfiguration,
    const OriginalInitializationOptions& options,
    const AacRateControlSettings& rateControl,
    const std::int32_t frameBudgetTargetBitsPerSecond,
    const AacEncoderHostErrors& errors)
{
    return createOwnedAacEncoderFromConfiguration(
        out, nativeConfiguration, options, &rateControl, nullptr,
        &frameBudgetTargetBitsPerSecond, false, errors);
}

void* CreateOwnedAacEncoderFromConfigurationWithFixedRateRequest(
    OwnedAacEncoderState** const out,
    const void* const nativeConfiguration,
    const OriginalInitializationOptions& options,
    const AacRateControlRequest& rateControl,
    const AacEncoderHostErrors& errors)
{
    return createOwnedAacEncoderFromConfiguration(
        out, nativeConfiguration, options, nullptr, &rateControl, nullptr, false, errors);
}

void* CreateOwnedAacEncoderFromConfigurationWithFixedRateRequest(
    OwnedAacEncoderState** const out,
    const void* const nativeConfiguration,
    const OriginalInitializationOptions& options,
    const AacRateControlRequest& rateControl,
    const std::int32_t frameBudgetTargetBitsPerSecond,
    const AacEncoderHostErrors& errors)
{
    return createOwnedAacEncoderFromConfiguration(
        out, nativeConfiguration, options, nullptr, &rateControl,
        &frameBudgetTargetBitsPerSecond, false, errors);
}

void* CreateOwnedAacEncoderFromConfigurationWithRateControl(
    OwnedAacEncoderState** const out,
    const void* const nativeConfiguration,
    const OriginalInitializationOptions& options,
    const AacRateControlSettings& rateControl,
    const AacEncoderHostErrors& errors)
{
    return createOwnedAacEncoderFromConfiguration(
        out, nativeConfiguration, options, &rateControl, nullptr, nullptr, true,
        errors);
}

void* CreateOwnedAacEncoderFromConfigurationWithRateControlRequest(
    OwnedAacEncoderState** const out,
    const void* const nativeConfiguration,
    const OriginalInitializationOptions& options,
    const AacRateControlRequest& rateControl,
    const AacEncoderHostErrors& errors)
{
    return createOwnedAacEncoderFromConfiguration(
        out, nativeConfiguration, options, nullptr, &rateControl, nullptr, true,
        errors);
}

void* CreateOwnedAacEncoderFromConfigurationWithQaacRateControlRequest(
    OwnedAacEncoderState** const out,
    const void* const nativeConfiguration,
    const OriginalInitializationOptions& options,
    const QaacRateControlRequest& rateControl,
    const AacEncoderHostErrors& errors)
{
    static constexpr char source[] =
        "catb::aac::recovered::CreateOwnedAacEncoderFromConfigurationWithQaacRateControlRequest";
    return createOwnedAacEncoderFromQaacRateControlRequest(
        out, nativeConfiguration, options, rateControl, nullptr, source, errors,
        false);
}

void* CreateOwnedAacEncoderFromConfigurationWithCapturedQaacRateControlRequest(
    OwnedAacEncoderState** const out,
    const void* const nativeConfiguration,
    const OriginalInitializationOptions& options,
    const QaacRateControlRequest& rateControl,
    const AacEncoderHostErrors& errors)
{
    static constexpr char source[] =
        "catb::aac::recovered::CreateOwnedAacEncoderFromConfigurationWithCapturedQaacRateControlRequest";
    return createOwnedAacEncoderFromQaacRateControlRequest(
        out, nativeConfiguration, options, rateControl, nullptr, source, errors,
        true);
}

void* CreateOwnedAacEncoderFromConfigurationWithQaacDefaultAacLcTvbr(
    OwnedAacEncoderState** const out,
    const void* const nativeConfiguration,
    const OriginalInitializationOptions& options,
    const AacEncoderHostErrors& errors)
{
    const QaacRateControlRequest request = {
        AacBitRateControlMode::Variable, kQaacDefaultAacLcTvbrQuality,
        kQaacDefaultCodecQualityOption, nullptr, 0};
    return CreateOwnedAacEncoderFromConfigurationWithCapturedQaacRateControlRequest(
        out, nativeConfiguration, options, request, errors);
}

void* CreateOwnedAacEncoderFromConfigurationWithQaacFixedRateRequest(
    OwnedAacEncoderState** const out,
    const void* const nativeConfiguration,
    const OriginalInitializationOptions& options,
    const QaacRateControlRequest& rateControl,
    const std::int32_t frameBudgetTargetBitsPerSecond,
    const AacEncoderHostErrors& errors)
{
    static constexpr char source[] =
        "catb::aac::recovered::CreateOwnedAacEncoderFromConfigurationWithQaacFixedRateRequest";
    return createOwnedAacEncoderFromQaacRateControlRequest(
        out, nativeConfiguration, options, rateControl,
        &frameBudgetTargetBitsPerSecond, source, errors, false);
}

void* CreateOwnedAacEncoderFromConfigurationWithTvbrSampleRate(
    OwnedAacEncoderState** const out,
    const void* const nativeConfiguration,
    const OriginalInitializationOptions& options,
    const AacRateControlSettings& rateControl,
    AacTvbrConfiguration* const selectedConfiguration,
    const AacEncoderHostErrors& errors)
{
    return createOwnedAacEncoderFromConfigurationAtTvbrRate(
        out, nativeConfiguration, options, rateControl, selectedConfiguration,
        errors);
}

void* CreateOwnedAacEncoderFromConfigurationWithQaacDefaultAacLcTvbrAtSelectedRate(
    OwnedAacEncoderState** const out,
    const void* const nativeConfiguration,
    const OriginalInitializationOptions& options,
    AacTvbrConfiguration* const selectedConfiguration,
    const AacEncoderHostErrors& errors)
{
    static constexpr char source[] =
        "catb::aac::recovered::CreateOwnedAacEncoderFromConfigurationWithQaacDefaultAacLcTvbrAtSelectedRate";
    AacRateControlSettings settings{};
    if (!ResolveQaacDefaultAacLcRateControlSettings(&settings)) {
        if (out != nullptr)
            *out = nullptr;
        if (selectedConfiguration != nullptr)
            *selectedConfiguration = {};
        return errors.createError(source, 0, nullptr,
                                  "could not resolve QAAC default AAC-LC settings");
    }
    return createOwnedAacEncoderFromConfigurationAtTvbrRate(
        out, nativeConfiguration, options, settings, selectedConfiguration,
        errors);
}

}  // namespace catb::aac::recovered
