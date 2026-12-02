#include "aac_lpcm_frame_encoder.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <limits>

namespace catb::aac::recovered {
namespace {

constexpr std::size_t kInterleavedScratchFrames = 4096;
constexpr float kMaximumScalableSourceSample =
    std::numeric_limits<float>::max() / kQaacNativeFloatInputScale;

bool isScalableSourceSample(const float sample) noexcept
{
    return std::isfinite(sample) &&
           sample <= kMaximumScalableSourceSample &&
           sample >= -kMaximumScalableSourceSample &&
           std::isfinite(sample * kQaacNativeFloatInputScale);
}

bool areScalableSourceSamples(
    const float* const* inputPlanar,
    const std::uint32_t channelCount,
    const std::size_t inputFrames) noexcept
{
    for (std::uint32_t channel = 0; channel < channelCount; ++channel) {
        for (std::size_t frame = 0; frame < inputFrames; ++frame) {
            if (!isScalableSourceSample(inputPlanar[channel][frame]))
                return false;
        }
    }
    return true;
}

void addStatistic(
    std::uint64_t* const total,
    const std::uint64_t amount,
    bool* const overflowed) noexcept
{
    const std::uint64_t maximum = std::numeric_limits<std::uint64_t>::max();
    if (amount > maximum - *total) {
        *total = maximum;
        *overflowed = true;
    } else {
        *total += amount;
    }
}

}  // namespace

bool ResolveAacLpcmInterleavedSampleFormat(
    const std::uint32_t bytesPerFrame,
    const std::uint32_t channelCount,
    const bool isFloat,
    const bool isSignedInteger,
    const bool isInterleaved,
    AacLpcmInterleavedSampleFormat* const format) noexcept
{
    if (format == nullptr || !isInterleaved || (isFloat && isSignedInteger) ||
        channelCount < 1 || channelCount > 2 || bytesPerFrame == 0 ||
        bytesPerFrame % channelCount != 0)
        return false;

    const std::uint32_t bytesPerSample = bytesPerFrame / channelCount;
    AacLpcmInterleavedSampleFormat resolved;
    if (isFloat) {
        if (bytesPerSample == sizeof(float))
            resolved = AacLpcmInterleavedSampleFormat::Float32;
        else if (bytesPerSample == sizeof(double))
            resolved = AacLpcmInterleavedSampleFormat::Float64;
        else
            return false;
    } else if (isSignedInteger) {
        if (bytesPerSample == sizeof(std::int16_t))
            resolved = AacLpcmInterleavedSampleFormat::SignedInt16;
        else if (bytesPerSample == sizeof(std::int32_t))
            resolved = AacLpcmInterleavedSampleFormat::SignedInt32;
        else
            return false;
    } else {
        return false;
    }

    *format = resolved;
    return true;
}

bool CalculateAacLpcmPacketTableInfo(
    const AacLpcmStreamStatistics& statistics,
    const std::uint64_t primingFrames,
    const std::uint64_t validFrames,
    AacLpcmPacketTableInfo* const packetTable) noexcept
{
    if (packetTable == nullptr || statistics.countersOverflowed ||
        statistics.encodedPackets >
            std::numeric_limits<std::uint64_t>::max() / 1024u ||
        statistics.encodedPackets * 1024u != statistics.encodedOutputFrames ||
        primingFrames > statistics.encodedOutputFrames)
        return false;

    const std::uint64_t remainingFrames =
        statistics.encodedOutputFrames - primingFrames;
    if (validFrames > remainingFrames)
        return false;

    *packetTable = {primingFrames, validFrames, remainingFrames - validFrames};
    return true;
}

bool AacLpcmFrameEncoder::Initialize(
    OwnedAacEncoderState* const encoderState,
    const double inputSampleRate,
    const double outputSampleRate) noexcept
{
    initialized_ = false;
    encoderState_ = nullptr;
    channelCount_ = 0;
    inputSampleRateHz_ = 0.0;
    outputSampleRateHz_ = 0.0;
    lastPacketBytes_ = 0;
    bufferedOutputFrames_ = 0;
    statistics_ = {};
    const std::uint32_t channelCount =
        GetOwnedAacEncoderChannelCount(encoderState);
    const std::int32_t encoderRate = GetOwnedAacEncoderSampleRate(encoderState);
    if (encoderState == nullptr || channelCount < 1 || channelCount > 2 ||
        encoderRate <= 0 || outputSampleRate != static_cast<double>(encoderRate) ||
        !resampler_.Initialize(inputSampleRate, outputSampleRate, channelCount))
        return false;

    void* core = nullptr;
    void* configuration = nullptr;
    std::memcpy(&core, GetOwnedAacEncoderOuterView(encoderState), sizeof(core));
    std::memcpy(&configuration, static_cast<unsigned char*>(core) + 8,
                sizeof(configuration));
    if (!inputFilter_.Initialize(configuration, channelCount,
                                  static_cast<std::uint32_t>(encoderRate)))
        return false;

    encoderState_ = encoderState;
    channelCount_ = channelCount;
    outputFrame_.fill(0.0f);
    frameFiltered_ = false;
    const std::uint32_t filterDelay =
        static_cast<std::uint32_t>(inputFilter_.DelayFrames());
    const std::uint32_t leadingPadding = (1024u - filterDelay % 1024u) % 1024u;
    const std::uint16_t leadingPackets =
        static_cast<std::uint16_t>((filterDelay + leadingPadding) / 1024u);
    auto* const outer = GetOwnedAacEncoderOuterView(encoderState);
    std::memcpy(outer + 0x68, &filterDelay, sizeof(filterDelay));
    std::memcpy(outer + 0x12c, &leadingPackets, sizeof(leadingPackets));
    // 3D9550 aligns filter delay to a packet boundary before 3D9300 emits it.
    bufferedOutputFrames_ = leadingPadding;
    inputSampleRateHz_ = inputSampleRate;
    outputSampleRateHz_ = outputSampleRate;
    initialized_ = true;
    return true;
}

bool AacLpcmFrameEncoder::Process(
    const float* const* const inputPlanar,
    const std::size_t inputFrames,
    const bool endOfInput,
    std::uint8_t* const output,
    const std::uint32_t outputCapacity,
    const AacFrameEncodingOptions& options,
    const AacEncoderHostErrors& errors,
    AacLpcmEncodingStep* const result)
{
    if (result == nullptr)
        return false;
    *result = {};
    result->bufferedOutputFrames = bufferedOutputFrames_;
    if (!initialized_ || (inputFrames != 0 && inputPlanar == nullptr))
        return false;
    for (std::uint32_t channel = 0; channel < channelCount_; ++channel) {
        if (inputFrames != 0 && inputPlanar[channel] == nullptr)
            return false;
    }

    if (bufferedOutputFrames_ < 1024) {
        if (!areScalableSourceSamples(inputPlanar, channelCount_, inputFrames))
            return false;

        float* planes[2] = {};
        for (std::uint32_t channel = 0; channel < channelCount_; ++channel)
            planes[channel] = outputFrame_.data() + channel * 1024u +
                              bufferedOutputFrames_;

        const bool resampled = resampler_.Process(
            inputPlanar, inputFrames, endOfInput, planes,
            1024u - bufferedOutputFrames_, &result->inputFramesConsumed,
            &result->resampledFramesProduced);
        addStatistic(&statistics_.inputFramesConsumed,
                     result->inputFramesConsumed, &statistics_.countersOverflowed);
        addStatistic(&statistics_.resampledFramesProduced,
                     result->resampledFramesProduced,
                     &statistics_.countersOverflowed);
        bufferedOutputFrames_ += result->resampledFramesProduced;
        result->bufferedOutputFrames = bufferedOutputFrames_;
        if (!resampled) {
            initialized_ = false;
            return false;
        }
    }

    if (bufferedOutputFrames_ == 1024) {
        if (inputFilter_.Enabled() && !frameFiltered_) {
            alignas(16) std::array<float, 2048> nativeInput;
            alignas(16) std::array<float, 2048> filtered;
            const float* inputPlanes[2] = {};
            float* outputPlanes[2] = {};
            for (std::uint32_t channel = 0; channel < channelCount_; ++channel) {
                inputPlanes[channel] = nativeInput.data() + channel * 1024u;
                outputPlanes[channel] = filtered.data() + channel * 1024u;
                for (std::size_t frame = 0; frame < 1024; ++frame) {
                    const std::size_t index = channel * 1024u + frame;
                    nativeInput[index] = outputFrame_[index] * kQaacNativeFloatInputScale;
                }
            }
            if (!inputFilter_.ProcessBlock(inputPlanes, outputPlanes, 1024))
                return false;
            for (std::size_t index = 0; index < channelCount_ * 1024u; ++index)
                outputFrame_[index] = filtered[index] / kQaacNativeFloatInputScale;
            frameFiltered_ = true;
        }
        // Once processing starts, encoder history may advance even on an error
        // or host exception. Restore only known admission failures for retry.
        bufferedOutputFrames_ = 0;
        result->bufferedOutputFrames = 0;
        result->encodeAttempted = true;
        result->encoding = EncodeOwnedAacFrame(
            encoderState_, outputFrame_.data(), output, outputCapacity, options,
            errors);
        if (result->encoding.status == 0 && result->encoding.error == nullptr &&
            result->encoding.bytesWritten != 0) {
            result->outputSamplesPerPacket = 1024;
            result->outputIncludesAdtsHeader =
                GetOwnedAacEncoderAdtsOutputEnabled(encoderState_);
            lastPacketBytes_ = result->encoding.bytesWritten;
            addStatistic(&statistics_.encodedPackets, 1,
                         &statistics_.countersOverflowed);
            addStatistic(&statistics_.encodedOutputFrames, 1024,
                         &statistics_.countersOverflowed);
            addStatistic(&statistics_.encodedBytes,
                         result->encoding.bytesWritten,
                         &statistics_.countersOverflowed);
        }
        if (result->encoding.status == -6 || result->encoding.status == -8) {
            bufferedOutputFrames_ = 1024;
            result->bufferedOutputFrames = bufferedOutputFrames_;
        } else {
            frameFiltered_ = false;
        }
    }
    return true;
}

bool AacLpcmFrameEncoder::ProcessInterleavedLpcm(
    const void* const input,
    const std::uint32_t bytesPerFrame,
    const std::uint32_t channelCount,
    const bool isFloat,
    const bool isSignedInteger,
    const bool isInterleaved,
    const std::size_t inputFrames,
    const bool endOfInput,
    std::uint8_t* const output,
    const std::uint32_t outputCapacity,
    const AacFrameEncodingOptions& options,
    const AacEncoderHostErrors& errors,
    AacLpcmEncodingStep* const result)
{
    if (result == nullptr)
        return false;

    *result = {};
    result->bufferedOutputFrames = bufferedOutputFrames_;
    AacLpcmInterleavedSampleFormat sampleFormat;
    if (!initialized_ || channelCount != channelCount_ ||
        !ResolveAacLpcmInterleavedSampleFormat(
            bytesPerFrame, channelCount, isFloat, isSignedInteger,
            isInterleaved, &sampleFormat))
        return false;

    return ProcessInterleaved(input, sampleFormat, inputFrames, endOfInput,
                              output, outputCapacity, options, errors, result);
}

bool AacLpcmFrameEncoder::ProcessInterleaved(
    const void* const input,
    const AacLpcmInterleavedSampleFormat sampleFormat,
    const std::size_t inputFrames,
    const bool endOfInput,
    std::uint8_t* const output,
    const std::uint32_t outputCapacity,
    const AacFrameEncodingOptions& options,
    const AacEncoderHostErrors& errors,
    AacLpcmEncodingStep* const result)
{
    if (result == nullptr)
        return false;

    switch (sampleFormat) {
    case AacLpcmInterleavedSampleFormat::SignedInt16:
        return ProcessInterleavedPcm16(
            static_cast<const std::int16_t*>(input), inputFrames, endOfInput,
            output, outputCapacity, options, errors, result);
    case AacLpcmInterleavedSampleFormat::SignedInt32:
        return ProcessInterleavedPcm32(
            static_cast<const std::int32_t*>(input), inputFrames, endOfInput,
            output, outputCapacity, options, errors, result);
    case AacLpcmInterleavedSampleFormat::Float32:
        return ProcessInterleavedFloat32(
            static_cast<const float*>(input), inputFrames, endOfInput,
            output, outputCapacity, options, errors, result);
    case AacLpcmInterleavedSampleFormat::Float64:
        return ProcessInterleavedFloat64(
            static_cast<const double*>(input), inputFrames, endOfInput,
            output, outputCapacity, options, errors, result);
    }

    *result = {};
    result->bufferedOutputFrames = bufferedOutputFrames_;
    return false;
}

bool AacLpcmFrameEncoder::ProcessInterleavedPcm16(
    const std::int16_t* const input,
    const std::size_t inputFrames,
    const bool endOfInput,
    std::uint8_t* const output,
    const std::uint32_t outputCapacity,
    const AacFrameEncodingOptions& options,
    const AacEncoderHostErrors& errors,
    AacLpcmEncodingStep* const result)
{
    if (result == nullptr)
        return false;
    *result = {};
    result->bufferedOutputFrames = bufferedOutputFrames_;
    if (!initialized_ || (inputFrames != 0 && input == nullptr))
        return false;
    if (inputFrames == 0) {
        return Process(nullptr, 0, endOfInput, output, outputCapacity, options,
                       errors, result);
    }

    const std::size_t chunkFrames =
        std::min(inputFrames, kInterleavedScratchFrames);
    std::array<float, 2 * kInterleavedScratchFrames> planar;
    if (!ConvertInterleavedPcm16ToPlanarFloat(
            input, channelCount_, chunkFrames, planar.data()))
        return false;

    const float* planes[2] = {planar.data(), nullptr};
    if (channelCount_ == 2)
        planes[1] = planar.data() + chunkFrames;
    return Process(planes, chunkFrames,
                   endOfInput && chunkFrames == inputFrames,
                   output, outputCapacity, options, errors, result);
}

bool AacLpcmFrameEncoder::ProcessInterleavedPcm32(
    const std::int32_t* const input,
    const std::size_t inputFrames,
    const bool endOfInput,
    std::uint8_t* const output,
    const std::uint32_t outputCapacity,
    const AacFrameEncodingOptions& options,
    const AacEncoderHostErrors& errors,
    AacLpcmEncodingStep* const result)
{
    if (result == nullptr)
        return false;
    *result = {};
    result->bufferedOutputFrames = bufferedOutputFrames_;
    if (!initialized_ || (inputFrames != 0 && input == nullptr))
        return false;
    if (inputFrames == 0) {
        return Process(nullptr, 0, endOfInput, output, outputCapacity, options,
                       errors, result);
    }

    const std::size_t chunkFrames =
        std::min(inputFrames, kInterleavedScratchFrames);
    std::array<float, 2 * kInterleavedScratchFrames> planar;
    if (!ConvertInterleavedQaacPcm32ToPlanarFloat(
            input, channelCount_, chunkFrames, planar.data()))
        return false;

    const float* planes[2] = {planar.data(), nullptr};
    if (channelCount_ == 2)
        planes[1] = planar.data() + chunkFrames;
    return Process(planes, chunkFrames,
                   endOfInput && chunkFrames == inputFrames,
                   output, outputCapacity, options, errors, result);
}

bool AacLpcmFrameEncoder::ProcessInterleavedFloat64(
    const double* const input,
    const std::size_t inputFrames,
    const bool endOfInput,
    std::uint8_t* const output,
    const std::uint32_t outputCapacity,
    const AacFrameEncodingOptions& options,
    const AacEncoderHostErrors& errors,
    AacLpcmEncodingStep* const result)
{
    if (result == nullptr)
        return false;
    *result = {};
    result->bufferedOutputFrames = bufferedOutputFrames_;
    if (!initialized_ || (inputFrames != 0 && input == nullptr))
        return false;
    if (inputFrames == 0) {
        return Process(nullptr, 0, endOfInput, output, outputCapacity, options,
                       errors, result);
    }

    const std::size_t chunkFrames =
        std::min(inputFrames, kInterleavedScratchFrames);
    std::array<float, 2 * kInterleavedScratchFrames> planar;
    if (!ConvertInterleavedFloat64ToPlanar(
            input, channelCount_, chunkFrames, planar.data()))
        return false;

    const float* planes[2] = {planar.data(), nullptr};
    if (channelCount_ == 2)
        planes[1] = planar.data() + chunkFrames;
    return Process(planes, chunkFrames,
                   endOfInput && chunkFrames == inputFrames,
                   output, outputCapacity, options, errors, result);
}

bool AacLpcmFrameEncoder::ProcessInterleavedFloat32(
    const float* const input,
    const std::size_t inputFrames,
    const bool endOfInput,
    std::uint8_t* const output,
    const std::uint32_t outputCapacity,
    const AacFrameEncodingOptions& options,
    const AacEncoderHostErrors& errors,
    AacLpcmEncodingStep* const result)
{
    if (result == nullptr)
        return false;
    *result = {};
    result->bufferedOutputFrames = bufferedOutputFrames_;
    if (!initialized_ || (inputFrames != 0 && input == nullptr))
        return false;
    if (inputFrames == 0) {
        return Process(nullptr, 0, endOfInput, output, outputCapacity, options,
                       errors, result);
    }

    const std::size_t chunkFrames =
        std::min(inputFrames, kInterleavedScratchFrames);
    std::array<float, 2 * kInterleavedScratchFrames> planar;
    if (!ConvertInterleavedFloat32ToPlanar(
            input, channelCount_, chunkFrames, planar.data()))
        return false;

    const float* planes[2] = {planar.data(), nullptr};
    if (channelCount_ == 2)
        planes[1] = planar.data() + chunkFrames;
    return Process(planes, chunkFrames,
                   endOfInput && chunkFrames == inputFrames,
                   output, outputCapacity, options, errors, result);
}

bool AacLpcmFrameEncoder::PadFinalBufferedFrameWithSilence(
    std::size_t* const paddingFrames) noexcept
{
    if (paddingFrames == nullptr || !ResamplerIsDrained() ||
        bufferedOutputFrames_ >= 1024)
        return false;

    const std::size_t padding = 1024u - bufferedOutputFrames_;
    for (std::uint32_t channel = 0; channel < channelCount_; ++channel) {
        std::fill_n(outputFrame_.data() + channel * 1024u + bufferedOutputFrames_,
                    padding, 0.0f);
    }
    bufferedOutputFrames_ = 1024;
    *paddingFrames = padding;
    addStatistic(&statistics_.paddedOutputFrames, padding,
                 &statistics_.countersOverflowed);
    return true;
}

bool AacLpcmFrameEncoder::DiscardBufferedSamples() noexcept
{
    if (!initialized_)
        return false;
    addStatistic(&statistics_.discardedOutputFrames, bufferedOutputFrames_,
                &statistics_.countersOverflowed);
    bufferedOutputFrames_ = 0;
    frameFiltered_ = false;
    return true;
}

std::uint32_t AacLpcmFrameEncoder::ChannelCount() const noexcept
{
    return channelCount_;
}

double AacLpcmFrameEncoder::InputSampleRateHz() const noexcept
{
    return inputSampleRateHz_;
}

double AacLpcmFrameEncoder::OutputSampleRateHz() const noexcept
{
    return outputSampleRateHz_;
}

double AacLpcmFrameEncoder::CurrentBitrateKbps() const noexcept
{
    if (lastPacketBytes_ == 0 || outputSampleRateHz_ <= 0.0)
        return 0.0;
    return static_cast<double>(lastPacketBytes_) * outputSampleRateHz_ * 8.0 /
           (1000.0 * 1024.0);
}

double AacLpcmFrameEncoder::OverallBitrateKbps() const noexcept
{
    if (statistics_.encodedBytes == 0 || statistics_.encodedOutputFrames == 0 ||
        outputSampleRateHz_ <= 0.0)
        return 0.0;
    return static_cast<double>(statistics_.encodedBytes) *
           outputSampleRateHz_ * 8.0 /
           (1000.0 * static_cast<double>(statistics_.encodedOutputFrames));
}

std::size_t AacLpcmFrameEncoder::BufferedOutputFrames() const noexcept
{
    return bufferedOutputFrames_;
}

std::size_t AacLpcmFrameEncoder::TrailingPaddingFrames() const noexcept
{
    return (1024u + 1024u / 16u) + 1024u + inputFilter_.DelayFrames();
}

bool AacLpcmFrameEncoder::ResamplerIsDrained() const noexcept
{
    return initialized_ && resampler_.IsDrained();
}

bool AacLpcmFrameEncoder::IsDrained() const noexcept
{
    return ResamplerIsDrained() && bufferedOutputFrames_ == 0;
}

AacLpcmStreamStatistics AacLpcmFrameEncoder::Statistics() const noexcept
{
    return statistics_;
}

}  // namespace catb::aac::recovered
