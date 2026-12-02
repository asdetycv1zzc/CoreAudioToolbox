#ifndef CATB_AAC_RECOVERED_AAC_ENCODER_H
#define CATB_AAC_RECOVERED_AAC_ENCODER_H

#include "aac_encoder_state.h"
#include "scalar_logarithm.h"

#include <cstdint>

namespace catb::aac::recovered {

inline constexpr float kQaacNativeFloatInputScale = 32768.0f;

struct AacFrameEncodingOptions {
    // Original per-frame input option. The recovered decision routine consumes
    // the channel's actual feature/history state when this byte enables it.
    std::uint8_t enableDecision;
    // Original 3D40D0 argument 2, forwarded to frame-budget construction.
    std::int32_t initialSyntaxBits;
    // Host policy for the original scalar-log error boundary. The finite
    // supported channel-preparation path does not invoke it.
    ScalarLogErrorHandler logarithmError;
};

struct AacFrameEncodingResult {
    // 0 success, -8 invalid pointers, -6 unsupported state/insufficient output,
    // -1 a processing error (including PAM scale-domain rejection; error carries
    // the host error object).
    std::int32_t status;
    void* error;
    std::uint32_t bytesWritten;
};

// Convert interleaved signed 16-bit LPCM frames to source-domain planar floats.
// Samples are normalized by 2^15; input and output buffers must not overlap.
bool ConvertInterleavedPcm16ToPlanarFloat(
    const std::int16_t* interleaved,
    std::uint32_t channelCount,
    std::size_t frameCount,
    float* planar) noexcept;

// Convert arbitrary interleaved signed LPCM frames to source-domain planar
// floats. Samples use 32-bit containers and are divided by 2^31; sub-32-bit
// LPCM must already be left-aligned. Input and output buffers must not overlap.
bool ConvertInterleavedQaacPcm32ToPlanarFloat(
    const std::int32_t* interleaved,
    std::uint32_t channelCount,
    std::size_t frameCount,
    float* planar) noexcept;

// Down-convert interleaved float64 LPCM frames to planar float32 without
// scaling. The streaming adapter validates finiteness and native input range.
bool ConvertInterleavedFloat64ToPlanar(
    const double* interleaved,
    std::uint32_t channelCount,
    std::size_t frameCount,
    float* planar) noexcept;

// Deinterleave arbitrary interleaved float32 frames without numeric scaling.
// Input and output buffers must not overlap.
bool ConvertInterleavedFloat32ToPlanar(
    const float* interleaved,
    std::uint32_t channelCount,
    std::size_t frameCount,
    float* planar) noexcept;

// Convert one interleaved 1024-frame signed LPCM block. This fixed-frame helper
// delegates to ConvertInterleavedQaacPcm32ToPlanarFloat.
bool ConvertInterleavedQaacPcm32FrameToPlanarFloat(
    const std::int32_t* interleaved,
    std::uint32_t channelCount,
    float* planar) noexcept;

// Deinterleave one interleaved 1024-frame float32 block without numeric scaling.
// Input and output buffers must not overlap; delegates to
// ConvertInterleavedFloat32ToPlanar.
bool ConvertInterleavedFloat32FrameToPlanar(
    const float* interleaved,
    std::uint32_t channelCount,
    float* planar) noexcept;

// Concrete recovered route: range update and analysis/input/model/side work,
// stereo tools, dynamic frame budget, PAM feedback/quantization, then original
// LC syntax and reservoir/ADTS accounting. Every algorithm stage is directly
// bound inside the library; host callbacks provide only error policies.
//
// Requires a state created by CreateOwnedAacEncoderState, 1024 planar float
// samples per channel, native analysis selector 0..6, and one ADTS raw-data block (or raw
// output) per call. Nonfinite input samples are rejected before processing.
// Input is QAAC source-domain float32. The native ordinary-float append path
// scales each sample by the captured 32768.0f coefficient before AAC analysis;
// the caller's buffer is not modified. QAAC's AAC source chain converts
// conventional signed integer LPCM (left-aligned in 32 bits) to float by dividing
// by 2^31; float32 LPCM is deinterleaved unchanged. Callers should supply those
// source-domain float values.
// The original source layout/configuration flags remain effective. This API
// supports the component domain documented by the state constructor and does
// not establish bit equivalence with a native runtime-selected implementation.
//
// outputCapacity must be at least GetOwnedAacEncoderOutputCapacityBytes(state),
// which bounds the backing writer. Admission failures occur before processing.
// Once processing starts, an error may leave history, frame counters and
// reservoir state advanced, preserving the original failure behavior.
AacFrameEncodingResult EncodeOwnedAacFrame(
    OwnedAacEncoderState* state,
    const float* planarPcm,
    std::uint8_t* output,
    std::uint32_t outputCapacity,
    const AacFrameEncodingOptions& options,
    const AacEncoderHostErrors& errors);

}  // namespace catb::aac::recovered

#endif
