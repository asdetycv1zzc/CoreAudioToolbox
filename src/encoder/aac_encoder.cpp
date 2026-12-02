#include "aac_encoder.h"

#include "aac_bitstream_defaults.h"
#include "bit_stream_operations.h"
#include "encoder_flow.h"
#include "pam_frame_step.h"
#include "pam_scalar_math.h"
#include "pam_stereo_defaults.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>

namespace catb::aac::recovered {
namespace {

constexpr char kSource[] = "catb::aac::recovered::EncodeOwnedAacFrame";
constexpr std::size_t kMaximumFrameSamples = 2u * 1024u;

template <typename T>
T Read(const void* base, std::size_t offset = 0) noexcept
{
    T value;
    std::memcpy(&value, static_cast<const unsigned char*>(base) + offset,
                sizeof(value));
    return value;
}

AacFrameEncodingResult AdmissionError(
    std::int32_t status, const AacEncoderHostErrors& errors, const char* message)
{
    return {status, errors.createError(kSource, 0, nullptr, "%s", message), 0};
}

}  // namespace

bool ConvertInterleavedPcm16ToPlanarFloat(
    const std::int16_t* const interleaved,
    const std::uint32_t channelCount,
    const std::size_t frameCount,
    float* const planar) noexcept
{
    if (interleaved == nullptr || planar == nullptr ||
        channelCount < 1 || channelCount > 2 ||
        frameCount > std::numeric_limits<std::size_t>::max() / channelCount)
        return false;

    const std::size_t sampleCount = frameCount * channelCount;
    if (sampleCount > std::numeric_limits<std::size_t>::max() / sizeof(float) ||
        sampleCount > std::numeric_limits<std::size_t>::max() / sizeof(*interleaved))
        return false;

    for (std::size_t frame = 0; frame < frameCount; ++frame) {
        for (std::uint32_t channel = 0; channel < channelCount; ++channel) {
            const std::size_t sourceIndex = frame * channelCount + channel;
            const std::size_t targetIndex = channel * frameCount + frame;
            planar[targetIndex] = static_cast<float>(interleaved[sourceIndex]) /
                                  32768.0f;
        }
    }
    return true;
}

bool ConvertInterleavedQaacPcm32ToPlanarFloat(
    const std::int32_t* const interleaved,
    const std::uint32_t channelCount,
    const std::size_t frameCount,
    float* const planar) noexcept
{
    if (interleaved == nullptr || planar == nullptr ||
        channelCount < 1 || channelCount > 2 ||
        frameCount > std::numeric_limits<std::size_t>::max() / channelCount)
        return false;

    const std::size_t sampleCount = frameCount * channelCount;
    if (sampleCount > std::numeric_limits<std::size_t>::max() / sizeof(float) ||
        sampleCount > std::numeric_limits<std::size_t>::max() / sizeof(*interleaved))
        return false;

    for (std::size_t frame = 0; frame < frameCount; ++frame) {
        for (std::uint32_t channel = 0; channel < channelCount; ++channel) {
            const std::size_t sourceIndex = frame * channelCount + channel;
            const std::size_t targetIndex = channel * frameCount + frame;
            planar[targetIndex] = static_cast<float>(interleaved[sourceIndex]) /
                                  2147483648.0f;
        }
    }
    return true;
}

bool ConvertInterleavedFloat64ToPlanar(
    const double* const interleaved,
    const std::uint32_t channelCount,
    const std::size_t frameCount,
    float* const planar) noexcept
{
    if (interleaved == nullptr || planar == nullptr ||
        channelCount < 1 || channelCount > 2 ||
        frameCount > std::numeric_limits<std::size_t>::max() / channelCount)
        return false;

    const std::size_t sampleCount = frameCount * channelCount;
    if (sampleCount > std::numeric_limits<std::size_t>::max() / sizeof(float) ||
        sampleCount > std::numeric_limits<std::size_t>::max() / sizeof(*interleaved))
        return false;

    for (std::size_t frame = 0; frame < frameCount; ++frame) {
        for (std::uint32_t channel = 0; channel < channelCount; ++channel) {
            const std::size_t sourceIndex = frame * channelCount + channel;
            const std::size_t targetIndex = channel * frameCount + frame;
            planar[targetIndex] = static_cast<float>(interleaved[sourceIndex]);
        }
    }
    return true;
}

bool ConvertInterleavedFloat32ToPlanar(
    const float* const interleaved,
    const std::uint32_t channelCount,
    const std::size_t frameCount,
    float* const planar) noexcept
{
    if (interleaved == nullptr || planar == nullptr ||
        channelCount < 1 || channelCount > 2 ||
        frameCount > std::numeric_limits<std::size_t>::max() / channelCount)
        return false;

    const std::size_t sampleCount = frameCount * channelCount;
    if (sampleCount > std::numeric_limits<std::size_t>::max() / sizeof(float))
        return false;

    for (std::size_t frame = 0; frame < frameCount; ++frame) {
        for (std::uint32_t channel = 0; channel < channelCount; ++channel) {
            const std::size_t sourceIndex = frame * channelCount + channel;
            const std::size_t targetIndex = channel * frameCount + frame;
            planar[targetIndex] = interleaved[sourceIndex];
        }
    }
    return true;
}

bool ConvertInterleavedQaacPcm32FrameToPlanarFloat(
    const std::int32_t* const interleaved,
    const std::uint32_t channelCount,
    float* const planar) noexcept
{
    return ConvertInterleavedQaacPcm32ToPlanarFloat(
        interleaved, channelCount, 1024, planar);
}

bool ConvertInterleavedFloat32FrameToPlanar(
    const float* const interleaved,
    const std::uint32_t channelCount,
    float* const planar) noexcept
{
    return ConvertInterleavedFloat32ToPlanar(
        interleaved, channelCount, 1024, planar);
}

AacFrameEncodingResult EncodeOwnedAacFrame(
    OwnedAacEncoderState* state,
    const float* planarPcm,
    std::uint8_t* output,
    std::uint32_t outputCapacity,
    const AacFrameEncodingOptions& options,
    const AacEncoderHostErrors& errors)
{
    if (state == nullptr || planarPcm == nullptr || output == nullptr)
        return AdmissionError(-8, errors, "invalid frame input/output pointers");
    const std::int32_t scalingSelector =
        GetOwnedAacEncoderPamCpuSelector(state);
    if (outputCapacity < GetOwnedAacEncoderOutputCapacityBytes(state))
        return AdmissionError(-6, errors, "output capacity is smaller than the owned writer");
    if (options.initialSyntaxBits < 0)
        return AdmissionError(-6, errors, "negative initial syntax bit count");
    const std::uint32_t channelCount = GetOwnedAacEncoderChannelCount(state);
    if (channelCount < 1 || channelCount > 2)
        return AdmissionError(-6, errors, "unsupported AAC channel count");
    std::array<float, kMaximumFrameSamples> nativePcm;
    const std::uint32_t sampleCount = channelCount * 1024u;
    for (std::uint32_t index = 0; index < sampleCount; ++index) {
        const float sample = planarPcm[index];
        if (!std::isfinite(sample))
            return AdmissionError(-6, errors, "nonfinite LPCM input sample");
        const float scaled = sample * kQaacNativeFloatInputScale;
        if (!std::isfinite(scaled))
            return AdmissionError(-6, errors, "native float input scaling overflow");
        nativePcm[index] = scaled;
    }

    auto* const outer = GetOwnedAacEncoderOuterView(state);
    void* const encoder = Read<void*>(outer, 0x18);
    if (Read<std::int32_t>(encoder, 0x48C) != 1 ||
        Read<std::int32_t>(encoder, 0x4A0) != 1 ||
        Read<std::uint8_t>(encoder, 0x4B4) != 0 ||
        Read<std::int32_t>(encoder, 0x49C) != 0)
        return AdmissionError(-6, errors, "unsupported multi-block or extended syntax state");

    void* const writer = Read<void*>(encoder, 0x4A8);
    ResetBitStreamWriter(writer);
    outer[0x160] = options.enableDecision;
    const EncoderFrameBindings frameBindings = {
        errors.createError, errors.reportError, GetOwnedAacEncoderPamCpuSelector(state)};
    void* error = ProcessAacFrameSelectorZero(
        outer, nativePcm.data(), frameBindings);
    if (error != nullptr)
        return {-1, error, 0};

    const auto stereo = MakeNativePamStereoSelectionBindings(
        errors.createError, errors.reportError, GetOwnedAacEncoderPamCpuSelector(state));
    PamChannelToolBindings tools;
    tools.errorFactory = errors.createError;
    tools.errorReporter = errors.reportError;
    tools.power = &EvaluatePamFloatPowerSelectorZero;
    tools.staticData = &NativePamChannelToolStaticData();
    tools.stereoSelection = &stereo;
    // The controlled element types are 0/1/3 and actual sequences are 0..3,
    // so the original uninitialized type-2 scratch input is never consumed.
    const PamFrameStepBindings pamBindings = {
        tools, {0, errors.createError},
        {options.logarithmError,
         NativePamScaledBlockBindings(&scalingSelector, nullptr), errors.createError},
        errors.createError, errors.reportError};
    error = ProcessPamFrameStepSelectorZero(
        outer, options.initialSyntaxBits, pamBindings);
    if (error != nullptr)
        return {-1, error, 0};

    // 3D9300 advances analysis/quantization during priming, but neither writes
    // syntax nor completes rate-control accounting before the leading boundary.
    if (Read<std::int32_t>(outer, 0x74) <
        static_cast<std::int32_t>(Read<std::uint16_t>(outer, 0x12c)))
        return {0, nullptr, 0};

    const auto assemblyBindings = MakeNativeAacFrameAssemblyBindings(
        errors.createError, errors.reportError);
    std::uint32_t byteCount = 0;
    error = AssembleEncodedFrame(GetOwnedAacEncoderAssemblyView(state), &byteCount,
                                 output, assemblyBindings);
    if (error != nullptr)
        return {-1, error, 0};
    CompleteOwnedAacEncoderPacket(
        state, byteCount, options.initialSyntaxBits, errors);
    return {0, nullptr, static_cast<std::uint32_t>(byteCount)};
}

}  // namespace catb::aac::recovered
