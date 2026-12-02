#ifndef CATB_AAC_RECOVERED_AAC_LPCM_FRAME_ENCODER_H
#define CATB_AAC_RECOVERED_AAC_LPCM_FRAME_ENCODER_H

#include "aac_encoder.h"
#include "aac_input_filter.h"
#include "aac_lpcm_resampler.h"

#include <cstddef>
#include <cstdint>
#include <array>

namespace catb::aac::recovered {

enum class AacLpcmInterleavedSampleFormat {
    SignedInt16,
    SignedInt32,
    Float32,
    Float64,
};

// Resolves the stored container type for interleaved LPCM. Packed PCM widths
// that are not 16/32-bit must be expanded by the source reader first.
bool ResolveAacLpcmInterleavedSampleFormat(
    std::uint32_t bytesPerFrame,
    std::uint32_t channelCount,
    bool isFloat,
    bool isSignedInteger,
    bool isInterleaved,
    AacLpcmInterleavedSampleFormat* format) noexcept;

struct AacLpcmStreamStatistics {
    std::uint64_t inputFramesConsumed = 0;
    std::uint64_t resampledFramesProduced = 0;
    std::uint64_t encodedPackets = 0;
    std::uint64_t encodedOutputFrames = 0;
    std::uint64_t encodedBytes = 0;
    std::uint64_t paddedOutputFrames = 0;
    std::uint64_t discardedOutputFrames = 0;
    bool countersOverflowed = false;
};

struct AacLpcmPacketTableInfo {
    std::uint64_t primingFrames = 0;
    std::uint64_t validFrames = 0;
    std::uint64_t remainderFrames = 0;
};

bool CalculateAacLpcmPacketTableInfo(
    const AacLpcmStreamStatistics& statistics,
    std::uint64_t primingFrames,
    std::uint64_t validFrames,
    AacLpcmPacketTableInfo* packetTable) noexcept;

struct AacLpcmEncodingStep {
    std::size_t inputFramesConsumed = 0;
    std::size_t resampledFramesProduced = 0;
    std::size_t bufferedOutputFrames = 0;
    std::uint32_t outputSamplesPerPacket = 0;
    bool outputIncludesAdtsHeader = false;
    bool encodeAttempted = false;
    AacFrameEncodingResult encoding{0, nullptr, 0};
};

// Couples the streaming LPCM resampler to the owned 1024-sample encoder entry.
// The encoder state is borrowed and must outlive this adapter.
class AacLpcmFrameEncoder {
public:
    AacLpcmFrameEncoder() noexcept = default;
    AacLpcmFrameEncoder(const AacLpcmFrameEncoder&) = delete;
    AacLpcmFrameEncoder& operator=(const AacLpcmFrameEncoder&) = delete;

    // Returns false unless outputSampleRate matches encoderState's stored rate.
    // The caller must not encode separately using encoderState while attached.
    bool Initialize(OwnedAacEncoderState* encoderState,
                    double inputSampleRate,
                    double outputSampleRate) noexcept;

    // Consumes source-rate planar float frames, resamples and buffers up to one
    // AAC frame, then encodes when exactly 1024 output samples are available.
    // inputFramesConsumed may be smaller than inputFrames; pass the remaining
    // suffix on the next call. A full frame rejected before processing remains
    // buffered for retry. A -1 frame-processing error consumes that frame.
    // True indicates the adapter step ran; inspect encoding.status separately
    // when encodeAttempted is true. Source floats must be finite and remain
    // finite after the native 32768 scale; invalid samples are rejected before
    // resampler advancement. False reports invalid arguments/samples
    // or resampler failure; any returned consumption counts still apply.
    // Host callback exceptions propagate, conservatively consuming an attempted
    // frame because encoder history may already have advanced.
    // A partial EOF tail remains buffered until explicitly padded or discarded.
    // Padding does not emit codec flush frames or construct gapless metadata.
    bool Process(const float* const* inputPlanar,
                 std::size_t inputFrames,
                 bool endOfInput,
                 std::uint8_t* output,
                 std::uint32_t outputCapacity,
                 const AacFrameEncodingOptions& options,
                 const AacEncoderHostErrors& errors,
                 AacLpcmEncodingStep* result);

    // Resolves the QAAC LPCM container metadata and dispatches to the typed
    // interleaved path. The source channel count must match this encoder.
    bool ProcessInterleavedLpcm(
        const void* input,
        std::uint32_t bytesPerFrame,
        std::uint32_t channelCount,
        bool isFloat,
        bool isSignedInteger,
        bool isInterleaved,
        std::size_t inputFrames,
        bool endOfInput,
        std::uint8_t* output,
        std::uint32_t outputCapacity,
        const AacFrameEncodingOptions& options,
        const AacEncoderHostErrors& errors,
        AacLpcmEncodingStep* result);

    // Dispatches an interleaved LPCM buffer by its declared sample format.
    // Integer PCM32 is signed and left-aligned; floating formats are IEEE.
    bool ProcessInterleaved(
        const void* input,
        AacLpcmInterleavedSampleFormat sampleFormat,
        std::size_t inputFrames,
        bool endOfInput,
        std::uint8_t* output,
        std::uint32_t outputCapacity,
        const AacFrameEncodingOptions& options,
        const AacEncoderHostErrors& errors,
        AacLpcmEncodingStep* result);

    // Interleaved variants convert at most 4096 source frames into fixed planar
    // scratch, then use the same resampler/frame path. PCM16 is signed 16-bit,
    // normalized by 2^15; PCM32 is signed, left-aligned in 32-bit containers,
    // and normalized by 2^31; float64 is down-converted to float32; float32
    // is copied unchanged. Conversion/sample validation failure consumes no
    // source frames and retains buffered output.
    // Larger input chunks advance through inputFramesConsumed; EOF is forwarded
    // only with the final chunk.
    bool ProcessInterleavedPcm16(
        const std::int16_t* input,
        std::size_t inputFrames,
        bool endOfInput,
        std::uint8_t* output,
        std::uint32_t outputCapacity,
        const AacFrameEncodingOptions& options,
        const AacEncoderHostErrors& errors,
        AacLpcmEncodingStep* result);
    bool ProcessInterleavedPcm32(
        const std::int32_t* input,
        std::size_t inputFrames,
        bool endOfInput,
        std::uint8_t* output,
        std::uint32_t outputCapacity,
        const AacFrameEncodingOptions& options,
        const AacEncoderHostErrors& errors,
        AacLpcmEncodingStep* result);
    bool ProcessInterleavedFloat64(
        const double* input,
        std::size_t inputFrames,
        bool endOfInput,
        std::uint8_t* output,
        std::uint32_t outputCapacity,
        const AacFrameEncodingOptions& options,
        const AacEncoderHostErrors& errors,
        AacLpcmEncodingStep* result);
    bool ProcessInterleavedFloat32(
        const float* input,
        std::size_t inputFrames,
        bool endOfInput,
        std::uint8_t* output,
        std::uint32_t outputCapacity,
        const AacFrameEncodingOptions& options,
        const AacEncoderHostErrors& errors,
        AacLpcmEncodingStep* result);

    // After resampler EOF is drained, fills the partial or empty frame with
    // positive float zero on every channel. Reports added output-rate frames
    // per channel through required paddingFrames; failure leaves it and the
    // buffer unchanged. Call Process(nullptr, 0, true, ...) to encode it.
    // The packet pump controls repetition from the native EOF-padding budget.
    bool PadFinalBufferedFrameWithSilence(std::size_t* paddingFrames) noexcept;

    // Explicitly drops the buffered resampled samples, including an incomplete
    // EOF tail or a full frame that the caller chooses not to retry.
    bool DiscardBufferedSamples() noexcept;

    std::uint32_t ChannelCount() const noexcept;
    double InputSampleRateHz() const noexcept;
    double OutputSampleRateHz() const noexcept;
    double CurrentBitrateKbps() const noexcept;
    double OverallBitrateKbps() const noexcept;
    std::size_t BufferedOutputFrames() const noexcept;
    // EOF padding excludes the already supplied leading packet alignment.
    std::size_t TrailingPaddingFrames() const noexcept;
    bool ResamplerIsDrained() const noexcept;
    bool IsDrained() const noexcept;
    AacLpcmStreamStatistics Statistics() const noexcept;

private:
    bool initialized_ = false;
    OwnedAacEncoderState* encoderState_ = nullptr;
    std::uint32_t channelCount_ = 0;
    double inputSampleRateHz_ = 0.0;
    double outputSampleRateHz_ = 0.0;
    std::uint32_t lastPacketBytes_ = 0;
    std::size_t bufferedOutputFrames_ = 0;
    bool frameFiltered_ = false;
    AacLpcmStreamStatistics statistics_{};
    std::array<float, 2048> outputFrame_{};
    AacInputFilter inputFilter_;
    AacLpcmResampler resampler_;
};

}  // namespace catb::aac::recovered

#endif
