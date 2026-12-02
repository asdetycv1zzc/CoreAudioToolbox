#include "qaac_encoder_adapter.h"

#include "aac_lc_audio_specific_config.h"
#include "aac_encoder_configuration.h"
#include "aac_rate_control.h"
#include "util.h"

extern "C" {
#include "lpc.h"
}

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <stdexcept>

namespace catb::aac::recovered {

// Host behavior from QAAC CoreAudioPaddedEncoder.cpp, not codec-side padding.
struct RecoveredAacEncoder::SmartPaddingState {
    util::FIFO<float> buffer;
    std::vector<std::uint8_t> heldPacket;
    std::uint32_t primingFrames = 2112;
    std::size_t packetsObserved = 0;
    bool draining = false;
};

namespace {
constexpr std::uint32_t kAudioFormatFlagIsNonInterleaved = 1u << 5;
constexpr unsigned kQaacLpcOrder = 32;

void ReverseQaacFrames(float* data, const unsigned frames,
                       const unsigned channels)
{
    unsigned i = 0;
    unsigned j = channels * (frames - 1);
    for (; i < j; i += channels, j -= channels) {
        for (unsigned channel = 0; channel < channels; ++channel)
            std::swap(data[i + channel], data[j + channel]);
    }
}

void ExtrapolateQaacFrames(float* input, const std::size_t inputFrames,
                           float* output, const std::size_t outputFrames,
                           const unsigned channels)
{
    float coefficients[kQaacLpcOrder];
    for (unsigned channel = 0; channel < channels; ++channel) {
        vorbis_lpc_from_data(input + channel, coefficients, inputFrames,
                             kQaacLpcOrder, channels);
        vorbis_lpc_predict(coefficients,
            input + channel + channels * (inputFrames - kQaacLpcOrder),
            kQaacLpcOrder, output + channel, outputFrames, channels);
    }
}

bool BuildQaacAacLcStateParameterSeed(
    const QaacAacLcStateSeed& seed,
    const std::uint32_t nativeMode,
    AacEncoderStateParameters* const out) noexcept
{
    if (out == nullptr || seed.sourceSampleRate <= 0 ||
        (seed.channelCount != 1 && seed.channelCount != 2))
        return false;

    AacEncoderStateParameters parameters{};
    // rawArgument5 must match the integer sample rate; rawArgument8 carries
    // QAAC's selected rate-control mode. The native AAC-LC defaults are 2/0.
    parameters.psychoacoustics = {
        1024, static_cast<float>(seed.sourceSampleRate), 0,
        static_cast<std::uint32_t>(seed.sourceSampleRate), nullptr,
        seed.rawArgument7, static_cast<std::uint16_t>(nativeMode), 0,
        2, 0, 0, seed.channelCount};
    parameters.modelOptions = seed.modelOptions;
    parameters.bitstream = {
        seed.sourceSampleRate, 0, 1024, 0, 0, 2, 3, 0,
        seed.bitstreamField124};
    parameters.outerWord114 = seed.outerWord114;
    parameters.outerWord128 = 0;  // Native component +0x7d0 default.
    parameters.auxiliaryNumericalPolicy = seed.auxiliaryNumericalPolicy;
    parameters.tvbrSampleRateHint = seed.tvbrSampleRateHint;
    parameters.analysisPowerAlignments = seed.analysisPowerAlignments;
    parameters.analysisPowerAlignmentCount = seed.analysisPowerAlignmentCount;
    *out = parameters;
    return true;
}
}

RecoveredAacEncoder::RecoveredAacEncoder(
    OwnedAacEncoderState* const ownedState,
    const AacFrameEncodingOptions& options,
    const AacEncoderHostErrors& errors,
    const bool padFinalFrameWithSilence,
    const double expectedSourceSampleRate)
    : ownedState_(ownedState),
      options_(options),
      errors_(errors),
      padFinalFrameWithSilence_(padFinalFrameWithSilence),
      expectedSourceSampleRate_(expectedSourceSampleRate)
{
    if (ownedState_ == nullptr)
        throw std::invalid_argument("AAC encoder state is null");
    if (!std::isfinite(expectedSourceSampleRate_) ||
        expectedSourceSampleRate_ < 0.0)
        throw std::invalid_argument("AAC source sample rate is invalid");
    if (GetOwnedAacEncoderAdtsOutputEnabled(ownedState_))
        throw std::invalid_argument(
            "QAAC sink adapter requires raw AAC access units");
}

RecoveredAacEncoder::~RecoveredAacEncoder()
{
    DestroyOwnedAacEncoderState(ownedState_);
}

std::unique_ptr<RecoveredAacEncoder> RecoveredAacEncoder::CreateFromQaacLpcmOptions(
    const QaacAacLcStateSeed& stateSeed,
    const std::uint32_t layoutWord0c,
    const std::int32_t qaacMethod,
    const double value,
    const std::uint32_t codecQualityOption,
    const AacFrameEncodingOptions& frameOptions,
    const AacEncoderHostErrors& errors,
    void** const error,
    const bool padFinalFrameWithSilence)
{
    if (error != nullptr)
        *error = nullptr;
    AacEncoderStateParameters parameters{};
    BitstreamElementRecord record{};
    const BitstreamElementRecord* elementPointer = nullptr;
    BitstreamEncoderLayout layout{};
    if (qaacMethod < 0 || qaacMethod > 3 ||
        !BuildQaacAacLcStateParameterSeed(
            stateSeed, static_cast<std::uint32_t>(qaacMethod), &parameters) ||
        !BuildDefaultAacLcElementLayout(stateSeed.channelCount, layoutWord0c,
            false, false, &record, &elementPointer, &layout)) {
        if (error != nullptr && errors.createError != nullptr)
            *error = errors.createError(
                "catb::aac::recovered::RecoveredAacEncoder::CreateFromQaacLpcmOptions",
                0, nullptr, "invalid QAAC AAC-LC state seed or layout");
        return {};
    }
    return CreateFromQaacOptionsImpl(layout, parameters,
        static_cast<AacBitRateControlMode>(qaacMethod), value, codecQualityOption,
        frameOptions, errors, error, padFinalFrameWithSilence, true);
}

std::unique_ptr<RecoveredAacEncoder> RecoveredAacEncoder::CreateFromQaacLpcmOptions(
    const QaacAacLcStateSeed& stateSeed,
    const std::uint32_t layoutWord0c,
    const bool requestTnsChannel0,
    const bool requestTnsChannel1,
    const std::int32_t qaacMethod,
    const double value,
    const std::uint32_t codecQualityOption,
    const AacFrameEncodingOptions& frameOptions,
    const AacEncoderHostErrors& errors,
    void** const error,
    const bool padFinalFrameWithSilence)
{
    if (error != nullptr)
        *error = nullptr;
    AacEncoderStateParameters parameters{};
    if (!BuildQaacAacLcStateParameterSeed(
            stateSeed, static_cast<std::uint32_t>(qaacMethod), &parameters)) {
        if (error != nullptr && errors.createError != nullptr)
            *error = errors.createError(
                "catb::aac::recovered::RecoveredAacEncoder::CreateFromQaacLpcmOptions",
                0, nullptr, "invalid QAAC AAC-LC state seed");
        return {};
    }
    return CreateFromQaacOptions(
        stateSeed.channelCount, layoutWord0c, requestTnsChannel0,
        requestTnsChannel1, parameters, qaacMethod, value,
        codecQualityOption, frameOptions, errors, error,
        padFinalFrameWithSilence);
}

std::unique_ptr<RecoveredAacEncoder>
RecoveredAacEncoder::CreateDefaultAacLcTvbrFromQaacLpcm(
    const QaacAacLcStateSeed& stateSeed,
    const std::uint32_t layoutWord0c,
    const bool requestTnsChannel0,
    const bool requestTnsChannel1,
    const AacFrameEncodingOptions& frameOptions,
    const AacEncoderHostErrors& errors,
    void** const error,
    const bool padFinalFrameWithSilence)
{
    if (error != nullptr)
        *error = nullptr;
    AacEncoderStateParameters parameters{};
    if (!BuildQaacAacLcStateParameterSeed(
            stateSeed, static_cast<std::uint32_t>(AacBitRateControlMode::Variable),
            &parameters)) {
        if (error != nullptr && errors.createError != nullptr)
            *error = errors.createError(
                "catb::aac::recovered::RecoveredAacEncoder::CreateDefaultAacLcTvbrFromQaacLpcm",
                0, nullptr, "invalid QAAC AAC-LC state seed");
        return {};
    }
    return CreateDefaultAacLcTvbr(
        stateSeed.channelCount, layoutWord0c, requestTnsChannel0,
        requestTnsChannel1, parameters, frameOptions, errors, error,
        padFinalFrameWithSilence);
}

std::unique_ptr<RecoveredAacEncoder> RecoveredAacEncoder::CreateDefaultAacLcTvbr(
    const std::uint32_t channelCount,
    const std::uint32_t layoutWord0c,
    const bool requestTnsChannel0,
    const bool requestTnsChannel1,
    AacEncoderStateParameters parameters,
    const AacFrameEncodingOptions& frameOptions,
    const AacEncoderHostErrors& errors,
    void** const error,
    const bool padFinalFrameWithSilence)
{
    return CreateFromQaacOptions(
        channelCount, layoutWord0c, requestTnsChannel0, requestTnsChannel1,
        parameters, AacBitRateControlMode::Variable,
        kQaacDefaultAacLcTvbrQuality, kQaacDefaultCodecQualityOption,
        frameOptions, errors, error, padFinalFrameWithSilence);
}

std::unique_ptr<RecoveredAacEncoder> RecoveredAacEncoder::CreateFromQaacOptions(
    const std::uint32_t channelCount,
    const std::uint32_t layoutWord0c,
    const bool requestTnsChannel0,
    const bool requestTnsChannel1,
    AacEncoderStateParameters parameters,
    const std::int32_t qaacMethod,
    const double value,
    const std::uint32_t codecQualityOption,
    const AacFrameEncodingOptions& frameOptions,
    const AacEncoderHostErrors& errors,
    void** const error,
    const bool padFinalFrameWithSilence)
{
    if (error != nullptr)
        *error = nullptr;
    AacBitRateControlMode mode;
    switch (qaacMethod) {
    case 0: mode = AacBitRateControlMode::Constant; break;
    case 1: mode = AacBitRateControlMode::Average; break;
    case 2: mode = AacBitRateControlMode::ConstrainedVariable; break;
    case 3: mode = AacBitRateControlMode::Variable; break;
    default:
        if (error != nullptr) {
            *error = errors.createError == nullptr ? nullptr : errors.createError(
                "catb::aac::recovered::RecoveredAacEncoder::CreateFromQaacOptions",
                0, nullptr, "unsupported QAAC AAC-LC rate-control method");
        }
        return {};
    }
    return CreateFromQaacOptions(
        channelCount, layoutWord0c, requestTnsChannel0, requestTnsChannel1,
        parameters, mode, value, codecQualityOption, frameOptions, errors,
        error, padFinalFrameWithSilence);
}

std::unique_ptr<RecoveredAacEncoder> RecoveredAacEncoder::CreateFromQaacOptions(
    const std::uint32_t channelCount,
    const std::uint32_t layoutWord0c,
    const bool requestTnsChannel0,
    const bool requestTnsChannel1,
    AacEncoderStateParameters parameters,
    const AacBitRateControlMode mode,
    const double value,
    const std::uint32_t codecQualityOption,
    const AacFrameEncodingOptions& frameOptions,
    const AacEncoderHostErrors& errors,
    void** const error,
    const bool padFinalFrameWithSilence)
{
    if (error != nullptr)
        *error = nullptr;
    BitstreamElementRecord record{};
    const BitstreamElementRecord* elementPointer = nullptr;
    BitstreamEncoderLayout layout{};
    if (!BuildDefaultAacLcElementLayout(
            channelCount, layoutWord0c, requestTnsChannel0,
            requestTnsChannel1, &record, &elementPointer, &layout)) {
        if (error != nullptr && errors.createError != nullptr)
            *error = errors.createError(
                "catb::aac::recovered::RecoveredAacEncoder::CreateFromQaacOptions",
                0, nullptr, "unsupported QAAC AAC-LC channel layout");
        return {};
    }
    parameters.psychoacoustics.channelCount = channelCount;
    return CreateFromQaacOptions(
        layout, parameters, mode, value, codecQualityOption, frameOptions,
        errors, error, padFinalFrameWithSilence);
}

std::unique_ptr<RecoveredAacEncoder> RecoveredAacEncoder::CreateFromQaacOptions(
    const BitstreamEncoderLayout& layout,
    AacEncoderStateParameters parameters,
    const AacBitRateControlMode mode,
    const double value,
    const std::uint32_t codecQualityOption,
    const AacFrameEncodingOptions& frameOptions,
    const AacEncoderHostErrors& errors,
    void** const error,
    const bool padFinalFrameWithSilence)
{
    return CreateFromQaacOptionsImpl(layout, parameters, mode, value,
        codecQualityOption, frameOptions, errors, error,
        padFinalFrameWithSilence, false);
}

std::unique_ptr<RecoveredAacEncoder> RecoveredAacEncoder::CreateFromQaacOptionsImpl(
    const BitstreamEncoderLayout& layout,
    AacEncoderStateParameters parameters,
    const AacBitRateControlMode mode,
    const double value,
    const std::uint32_t codecQualityOption,
    const AacFrameEncodingOptions& frameOptions,
    const AacEncoderHostErrors& errors,
    void** const error,
    const bool padFinalFrameWithSilence,
    const bool nativeDefaultElementTools)
{
    if (error != nullptr)
        *error = nullptr;
    if (layout.channelCount < 1 || layout.channelCount > 2) {
        if (error != nullptr && errors.createError != nullptr)
            *error = errors.createError(
                "catb::aac::recovered::RecoveredAacEncoder::CreateFromQaacOptions",
                0, nullptr, "unsupported QAAC AAC-LC channel count");
        return {};
    }

    const double expectedSourceSampleRate =
        static_cast<double>(parameters.bitstream.sampleRate);
    std::int32_t channelWords80[2]{};
    std::int32_t channelWordsA0[2]{};
    for (std::int32_t channel = 0; channel < layout.channelCount; ++channel) {
        channelWords80[channel] = channel;
        channelWordsA0[channel] = layout.channelCount;
    }
    parameters.channelWords80 = channelWords80;
    parameters.channelWordsA0 = channelWordsA0;
    parameters.psychoacoustics.frameLength = 1024;
    parameters.psychoacoustics.channelCount =
        static_cast<std::uint32_t>(layout.channelCount);
    parameters.psychoacoustics.rawArgument11 = 0;
    parameters.bitstream.frameLength = 1024;
    parameters.bitstream.field358Value = 0;
    parameters.bitstream.field4B0Value = 2;
    parameters.bitstream.field0Value = 3;
    parameters.bitstream.field488Value = 0;

    if (mode == AacBitRateControlMode::Variable) {
        const std::int32_t sourceRate = parameters.bitstream.sampleRate;
        AacRateControlSettings settings{};
        AacTvbrConfiguration selection{};
        AacTvbrConfiguration stableSelection{};
        if (parameters.psychoacoustics.sampleRate !=
                static_cast<float>(sourceRate) ||
            !ResolveCapturedQaacRateControlSettings(
                mode, value, codecQualityOption, sourceRate,
                static_cast<std::uint32_t>(layout.channelCount), &settings) ||
            !ResolveAacDefaultTvbrConfiguration(
                settings, sourceRate,
                static_cast<std::uint32_t>(layout.channelCount),
                parameters.tvbrSampleRateHint, &selection) ||
            !ResolveAacDefaultTvbrConfiguration(
                settings, selection.sampleRate,
                static_cast<std::uint32_t>(layout.channelCount),
                parameters.tvbrSampleRateHint, &stableSelection) ||
            stableSelection.sampleRate != selection.sampleRate ||
            stableSelection.targetBitsPerSecond != selection.targetBitsPerSecond ||
            stableSelection.perChannelTargetBitsPerSecond !=
                selection.perChannelTargetBitsPerSecond ||
            stableSelection.adjustedQuality != selection.adjustedQuality) {
            if (error != nullptr && errors.createError != nullptr)
                *error = errors.createError(
                    "catb::aac::recovered::RecoveredAacEncoder::CreateFromQaacOptions",
                    0, nullptr, "unsupported or unstable QAAC TVBR sample-rate selection");
            return {};
        }
        parameters.bitstream.sampleRate = selection.sampleRate;
        parameters.psychoacoustics.sampleRate =
            static_cast<float>(selection.sampleRate);
    }

    if (!ApplyCapturedQaacRateControlSettingsToEncoderState(
            mode, value, codecQualityOption, &parameters)) {
        if (error != nullptr && errors.createError != nullptr)
            *error = errors.createError(
                "catb::aac::recovered::RecoveredAacEncoder::CreateFromQaacOptions",
                0, nullptr, "unsupported QAAC AAC-LC rate-control request");
        return {};
    }

    BitstreamElementRecord nativeRecord{};
    const BitstreamElementRecord* nativeElementPointer = nullptr;
    BitstreamEncoderLayout nativeLayout{};
    if (nativeDefaultElementTools && !BuildNativeQaacAacLcElementLayout(
            static_cast<std::uint32_t>(layout.channelCount), layout.word0c,
            parameters.psychoacoustics.rawArgument4,
            parameters.psychoacoustics.rawArgument9,
            &nativeRecord, &nativeElementPointer, &nativeLayout)) {
        if (error != nullptr && errors.createError != nullptr)
            *error = errors.createError(
                "catb::aac::recovered::RecoveredAacEncoder::CreateFromQaacOptions",
                0, nullptr, "native AAC-LC factory layout failed");
        return {};
    }
    const BitstreamEncoderLayout& selectedLayout =
        nativeDefaultElementTools ? nativeLayout : layout;
    OwnedAacEncoderState* state = nullptr;
    void* const createError =
        CreateOwnedAacEncoderState(&state, selectedLayout, parameters, errors);
    if (createError != nullptr) {
        if (error != nullptr)
            *error = createError;
        return {};
    }

    try {
        return std::unique_ptr<RecoveredAacEncoder>(
            new RecoveredAacEncoder(state, frameOptions, errors,
                                   padFinalFrameWithSilence,
                                   expectedSourceSampleRate));
    } catch (...) {
        DestroyOwnedAacEncoderState(state);
        throw;
    }
}

void RecoveredAacEncoder::EnableQaacSmartPadding(const std::uint32_t primingFrames)
{
    if (initialized_ || primingFrames > 2112)
        throw std::invalid_argument("Invalid QAAC smart-padding configuration");
    smartPadding_ = std::make_unique<SmartPaddingState>();
    smartPadding_->primingFrames = primingFrames;
}

void RecoveredAacEncoder::ExtrapolateQaacStart()
{
    auto& state = *smartPadding_;
    const unsigned channels = inputDescription_.mChannelsPerFrame;
    const unsigned bytesPerFrame = inputDescription_.mBytesPerFrame;
    const unsigned packetFrames = outputDescription_.mFramesPerPacket;
    const unsigned halfPacket = packetFrames / 2;
    const unsigned padding = state.primingFrames + 3 * packetFrames -
                             2112 - halfPacket;
    std::vector<float> initial(halfPacket * channels);
    const std::size_t read = readSamplesFull(source_.get(), initial.data(), halfPacket);
    state.buffer.reserve(halfPacket + read + padding);
    if (padding > 0) {
        std::memset(state.buffer.write_ptr(), 0, padding * bytesPerFrame);
        state.buffer.commit(padding);
    }
    if (read < 2 * kQaacLpcOrder) {
        std::memset(state.buffer.write_ptr(), 0, halfPacket * bytesPerFrame);
    } else {
        ReverseQaacFrames(initial.data(), read, channels);
        ExtrapolateQaacFrames(initial.data(), read, state.buffer.write_ptr(),
                              halfPacket, channels);
        ReverseQaacFrames(state.buffer.write_ptr(), halfPacket, channels);
        ReverseQaacFrames(initial.data(), read, channels);
    }
    state.buffer.commit(halfPacket);
    std::copy(initial.begin(), initial.begin() + read * channels,
              state.buffer.write_ptr());
    state.buffer.commit(read);
}

void RecoveredAacEncoder::ExtrapolateQaacEnd()
{
    auto& state = *smartPadding_;
    const unsigned packetFrames = outputDescription_.mFramesPerPacket;
    const unsigned bytesPerFrame = inputDescription_.mBytesPerFrame;
    const std::size_t count = state.buffer.count();
    state.buffer.reserve(packetFrames);
    if (count >= 2 * kQaacLpcOrder) {
        ExtrapolateQaacFrames(state.buffer.read_ptr(), count, state.buffer.write_ptr(),
                              packetFrames, inputDescription_.mChannelsPerFrame);
    } else {
        std::memset(state.buffer.write_ptr(), 0, packetFrames * bytesPerFrame);
    }
    state.buffer.commit(packetFrames);
}

std::size_t RecoveredAacEncoder::ReadQaacSmartPaddingFrames(
    void* buffer, const std::size_t requestedFrames)
{
    auto& state = *smartPadding_;
    const unsigned packetFrames = outputDescription_.mFramesPerPacket;
    const unsigned bytesPerFrame = inputDescription_.mBytesPerFrame;
    if (!state.draining) {
        if (samplesRead() == 0)
            ExtrapolateQaacStart();
        const std::int64_t needed = static_cast<std::int64_t>(requestedFrames) +
            packetFrames - static_cast<std::int64_t>(state.buffer.count());
        if (needed > 0) {
            state.buffer.reserve(needed);
            const std::size_t read = readSamplesFull(
                source_.get(), state.buffer.write_ptr(), needed);
            state.buffer.commit(read);
            if (read == 0) {
                ExtrapolateQaacEnd();
                state.draining = true;
            }
        }
    }
    const std::size_t available = state.draining ? state.buffer.count()
        : state.buffer.count() - packetFrames;
    const std::size_t count = std::min(requestedFrames, available);
    if (count != 0)
        std::memcpy(buffer, state.buffer.read(count), count * bytesPerFrame);
    return count;
}

void RecoveredAacEncoder::setSource(const std::shared_ptr<ISource>& source)
{
    if (source == nullptr)
        throw std::invalid_argument("AAC LPCM source is null");
    if (initialized_)
        throw std::logic_error("AAC LPCM source is already initialized");

    const ca::AudioStreamBasicDescription& description =
        source->getSampleFormat();
    const std::uint32_t channelCount =
        GetOwnedAacEncoderChannelCount(ownedState_);
    if (expectedSourceSampleRate_ > 0.0 &&
        description.mSampleRate != expectedSourceSampleRate_)
        throw std::invalid_argument(
            "QAAC LPCM source rate differs from encoder configuration");
    if (description.mFormatID != 'lpcm' || description.mSampleRate <= 0.0 ||
        description.mChannelsPerFrame != channelCount ||
        description.mBytesPerFrame == 0)
        throw std::invalid_argument("Unsupported QAAC LPCM source description");

    AacLpcmInterleavedSampleFormat sampleFormat;
    const bool isFloat =
        (description.mFormatFlags & ca::kAudioFormatFlagIsFloat) != 0;
    const bool isSignedInteger =
        (description.mFormatFlags & ca::kAudioFormatFlagIsSignedInteger) != 0;
    const bool isInterleaved =
        (description.mFormatFlags & kAudioFormatFlagIsNonInterleaved) == 0;
    if (!ResolveAacLpcmInterleavedSampleFormat(
            description.mBytesPerFrame, channelCount, isFloat, isSignedInteger,
            isInterleaved, &sampleFormat))
        throw std::invalid_argument("Unsupported QAAC LPCM sample format");

    if (smartPadding_ != nullptr) {
        if (sampleFormat != AacLpcmInterleavedSampleFormat::Float32)
            throw std::invalid_argument("QAAC smart padding requires float32 LPCM");
        smartPadding_->buffer.set_unit(channelCount);
    }

    const double outputRate = GetOwnedAacEncoderSampleRate(ownedState_);
    if (!frameEncoder_.Initialize(ownedState_, description.mSampleRate,
                                  outputRate))
        throw std::runtime_error("AAC LPCM frame encoder initialization failed");
    if (!packetPump_.Initialize(
            &frameEncoder_, sampleFormat, description.mBytesPerFrame, 1024,
            GetOwnedAacEncoderOutputCapacityBytes(ownedState_),
            padFinalFrameWithSilence_, options_, errors_))
        throw std::runtime_error("AAC LPCM packet pump initialization failed");

    source_ = source;
    inputDescription_ = description;
    outputDescription_ = {};
    outputDescription_.mSampleRate = outputRate;
    outputDescription_.mFormatID = 'aac ';
    outputDescription_.mFramesPerPacket = 1024;
    outputDescription_.mChannelsPerFrame = channelCount;
    statistics_.setBasicDescription(outputDescription_);
    initialized_ = true;
}

void RecoveredAacEncoder::setSink(const std::shared_ptr<ISink>& sink)
{
    if (sink == nullptr)
        throw std::invalid_argument("AAC packet sink is null");
    sink_ = sink;
}

std::uint32_t RecoveredAacEncoder::encodeChunk(const std::uint32_t packetLimit)
{
    if (!initialized_ || source_ == nullptr || sink_ == nullptr)
        throw std::logic_error("AAC encoder is not connected to source and sink");
    std::uint32_t packetsWritten = 0;
    if (!packetPump_.EncodeChunk(packetLimit, readFrames, writePacket, this,
                                 &packetsWritten))
        throw std::runtime_error("AAC LPCM packet pump failed");
    return packetsWritten;
}

ISource* RecoveredAacEncoder::src()
{
    return source_.get();
}

const ca::AudioStreamBasicDescription&
RecoveredAacEncoder::getInputDescription() const
{
    return inputDescription_;
}

const ca::AudioStreamBasicDescription&
RecoveredAacEncoder::getOutputDescription() const
{
    return outputDescription_;
}

std::uint64_t RecoveredAacEncoder::samplesRead() const
{
    if (source_ == nullptr)
        return 0;
    const std::int64_t position = source_->getPosition();
    return position > 0 ? static_cast<std::uint64_t>(position) : 0;
}

std::uint64_t RecoveredAacEncoder::samplesWritten() const
{
    return statistics_.samplesWritten();
}

std::uint64_t RecoveredAacEncoder::framesWritten() const
{
    return statistics_.framesWritten();
}

double RecoveredAacEncoder::currentBitrate() const
{
    return statistics_.currentBitrate();
}

double RecoveredAacEncoder::overallBitrate() const
{
    return statistics_.overallBitrate();
}

bool RecoveredAacEncoder::getPacketTableInfo(
    const std::uint64_t primingFrames,
    const std::uint64_t validFrames,
    ca::AudioFilePacketTableInfo* const packetTable) const noexcept
{
    if (packetTable == nullptr)
        return false;
    AacLpcmPacketTableInfo calculated;
    auto streamStatistics = packetPump_.Statistics();
    if (smartPadding_ != nullptr) {
        streamStatistics.encodedPackets = statistics_.framesWritten();
        streamStatistics.encodedOutputFrames = statistics_.samplesWritten();
    }
    if (!CalculateAacLpcmPacketTableInfo(
            streamStatistics, primingFrames, validFrames, &calculated) ||
        calculated.validFrames >
            static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max()) ||
        calculated.primingFrames >
            static_cast<std::uint64_t>(std::numeric_limits<std::int32_t>::max()) ||
        calculated.remainderFrames >
            static_cast<std::uint64_t>(std::numeric_limits<std::int32_t>::max()))
        return false;

    *packetTable = {
        static_cast<std::int64_t>(calculated.validFrames),
        static_cast<std::int32_t>(calculated.primingFrames),
        static_cast<std::int32_t>(calculated.remainderFrames),
    };
    return true;
}

std::vector<std::uint8_t> RecoveredAacEncoder::getMagicCookie() const
{
    std::vector<std::uint8_t> cookie(32);
    std::size_t bytesWritten = 0;
    if (!BuildAacLcEsdsMagicCookie(
            static_cast<std::uint32_t>(outputDescription_.mSampleRate),
            outputDescription_.mChannelsPerFrame, cookie.data(), cookie.size(),
            &bytesWritten))
        throw std::runtime_error("AAC ESDS magic-cookie generation failed");
    cookie.resize(bytesWritten);
    return cookie;
}

std::vector<std::uint8_t> RecoveredAacEncoder::getAudioSpecificConfig() const
{
    std::vector<std::uint8_t> config(5);
    std::size_t bytesWritten = 0;
    if (!BuildAacLcAudioSpecificConfig(
            static_cast<std::uint32_t>(outputDescription_.mSampleRate),
            outputDescription_.mChannelsPerFrame, config.data(), config.size(),
            &bytesWritten))
        throw std::runtime_error("AAC AudioSpecificConfig generation failed");
    config.resize(bytesWritten);
    return config;
}

std::size_t RecoveredAacEncoder::readFrames(
    void* const context,
    void* const buffer,
    const std::size_t requestedFrames)
{
    auto* const encoder = static_cast<RecoveredAacEncoder*>(context);
    return encoder->smartPadding_ != nullptr
        ? encoder->ReadQaacSmartPaddingFrames(buffer, requestedFrames)
        : readSamplesFull(encoder->source_.get(), buffer, requestedFrames);
}

bool RecoveredAacEncoder::writePacket(
    void* const context,
    const std::uint8_t* const packet,
    const std::size_t packetBytes,
    const std::uint32_t samplesPerPacket,
    const bool includesAdtsHeader)
{
    auto* const encoder = static_cast<RecoveredAacEncoder*>(context);
    if (includesAdtsHeader || packet == nullptr || packetBytes == 0 ||
        packetBytes > std::numeric_limits<std::uint32_t>::max())
        return false;
    if (encoder->smartPadding_ != nullptr) {
        auto& state = *encoder->smartPadding_;
        // Original writeSamplesLC emits the previous packet only after three
        // leading packets; the final held packet is never emitted.
        if (!state.heldPacket.empty() && ++state.packetsObserved > 3) {
            encoder->sink_->writeSamples(
                state.heldPacket.data(), state.heldPacket.size(), samplesPerPacket);
            encoder->statistics_.updateWritten(
                samplesPerPacket, static_cast<std::uint32_t>(state.heldPacket.size()));
        }
        state.heldPacket.assign(packet, packet + packetBytes);
    } else {
        encoder->sink_->writeSamples(packet, packetBytes, samplesPerPacket);
        encoder->statistics_.updateWritten(
            samplesPerPacket, static_cast<std::uint32_t>(packetBytes));
    }
    return true;
}

}  // namespace catb::aac::recovered
