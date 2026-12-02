#ifndef CATB_AAC_RECOVERED_BITSTREAM_ENCODER_STATE_H
#define CATB_AAC_RECOVERED_BITSTREAM_ENCODER_STATE_H

#include "bit_writer.h"
#include "frame_assembly.h"

#include <cstddef>
#include <cstdint>

namespace catb::aac::recovered {

// The native clone stride is 0x40 bytes. Only the first DWORD's type is
// interpreted by this constructor; all remaining record bytes are copied.
struct BitstreamElementRecord {
    std::int32_t type;
    std::uint8_t fields04[0x3c];
};

// The 24-byte header copied to encoder+0x10. The factory replaces its pointer
// with an independently owned table and contiguous cloned element records.
struct BitstreamEncoderLayout {
    // Internal psychoacoustic/TNS selector normalized from descriptor +0x28;
    // canonical AAC mono/stereo tags map to 0/1. TNS accepts 0..10, with 0
    // selecting one setup variant and 1..10 selecting the other.
    std::uint32_t word00;
    std::int32_t channelCount;
    std::int32_t elementCount;
    std::uint32_t word0c;
    const BitstreamElementRecord* const* elements;
};

struct BitstreamEncoderParameters {
    std::int32_t sampleRate;
    std::int32_t field0DCValue;
    std::int32_t frameLength;
    std::int32_t field358Value;
    std::uint16_t wordOption;
    std::int32_t field4B0Value;
    std::uint32_t field0Value;
    std::uint8_t field488Value;
    std::uint32_t field124Value;
};

static_assert(sizeof(BitstreamElementRecord) == 0x40);
static_assert(offsetof(BitstreamElementRecord, fields04) == 4);
static_assert(sizeof(BitstreamEncoderLayout) == 0x18);
static_assert(offsetof(BitstreamEncoderLayout, channelCount) == 4);
static_assert(offsetof(BitstreamEncoderLayout, elementCount) == 8);
static_assert(offsetof(BitstreamEncoderLayout, elements) == 0x10);

inline constexpr std::size_t kBitstreamEncoderNativeBytes = 0x4b8;

struct OwnedBitstreamEncoderState;

// Recovered 3E5A40 with actual 4060D0 ratio tables, the existing recovered
// 3F5820 reservoir initializer, and actual 3F3570/setter writer initialization.
// Supported domain: frameLength 1024, one of the original twelve sample rates,
// 1..8 channels, 1..8 element records of native types 0/1/2/3/5, positive
// field0DCValue, and wordOption 0..3. Unsupported inputs return a host error;
// no alternative default parameter values are substituted.
//
// The host error factory must be valid and return a nonnull error on failure.
// The out pointer changes only on success. All backing allocations are owned
// here; the original +0x468 external output-buffer slot starts null.
// Scalar smoothing uses the recovered 6038A0 normal finite runtime-zero
// polynomial/table path. The current SSE rounding mode is retained.
void* CreateOwnedBitstreamEncoderState(
    OwnedBitstreamEncoderState** out,
    const BitstreamEncoderParameters& parameters,
    const BitstreamEncoderLayout& layout,
    FrameAssemblyErrorFactory createError) noexcept;

unsigned char* GetOwnedBitstreamEncoderNativeView(
    OwnedBitstreamEncoderState* owner) noexcept;
const unsigned char* GetOwnedBitstreamEncoderNativeView(
    const OwnedBitstreamEncoderState* owner) noexcept;
BitWriterState* GetOwnedBitstreamEncoderBitWriter(
    OwnedBitstreamEncoderState* owner) noexcept;
const BitWriterState* GetOwnedBitstreamEncoderBitWriter(
    const OwnedBitstreamEncoderState* owner) noexcept;
void DestroyOwnedBitstreamEncoderState(OwnedBitstreamEncoderState* owner) noexcept;

// Original 3F31E0. NativeView is an allocated 0x4b8 encoder with supported
// sampleRate at +4, positive channelCount at +0x35c and initialized selector
// at +0x364. This finite binding requires rate 1024 and positive sampleCount;
// its scalar inputs are rate/sampleRate divided
// independently by the original two smoothing denominators. The observed
// 100000/1000000 initial range limits are computed state, not a fixed budget.
void ConfigureBitstreamEncoderRangesSelectorZero(
    void* nativeView, std::int32_t rate, std::int32_t sampleCount,
    std::uint32_t blockAlign) noexcept;

// Original 3F2A50, called by the packet-completion path 3D3E40. Updates the
// emitted-bit history and CVBR/ABR search bounds for the next frame. The native
// range configuration must already be initialized; excludedBits is used only
// when encoder+3fc is nonzero.
void UpdateBitstreamEncoderPacketStatisticsSelectorZero(
    void* nativeView, std::int32_t packetBits,
    std::int32_t excludedBits) noexcept;

}  // namespace catb::aac::recovered

#endif
