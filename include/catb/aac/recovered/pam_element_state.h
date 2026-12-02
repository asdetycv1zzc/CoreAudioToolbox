#ifndef CATB_AAC_RECOVERED_PAM_ELEMENT_STATE_H
#define CATB_AAC_RECOVERED_PAM_ELEMENT_STATE_H

#include "bitstream_encoder_state.h"
#include "frame_assembly.h"

#include <cstddef>
#include <cstdint>

namespace catb::aac::recovered {

inline constexpr std::size_t kPsychoacousticElementNativeHeaderBytes = 0x18;
inline constexpr std::size_t kPsychoacousticElementNativeRecordBytes = 0x50;
inline constexpr std::size_t kPsychoacousticElementUserRecordBytes = 0x40;

// Exact 3EB7C0-owned header. elements points to channelCount-sized storage of
// 0x50-byte rows; only the first 0x40 bytes of each row come from user layout.
struct PsychoacousticElementToolNativeState {
    std::uint32_t channelCount;
    std::int32_t elementCount;
    std::int32_t frameLength;
    std::uint32_t reserved0c;
    void* elements;
};

static_assert(sizeof(PsychoacousticElementToolNativeState) ==
              kPsychoacousticElementNativeHeaderBytes);
static_assert(offsetof(PsychoacousticElementToolNativeState, elements) == 0x10);

// Static words used by the exact sample-rate gate and 40E180's bitrate scale.
// sampleRateWords contains 12 positive integer rates followed by four 0xFFFFFFFF
// sentinels. The DWORDs are integers, not IEEE-754 encodings.
struct PsychoacousticElementStaticData {
    const std::uint32_t* sampleRateWords;
    std::size_t sampleRateWordCount;
    std::uint32_t bitrateScaleWord;
};

const PsychoacousticElementStaticData*
GetNativePsychoacousticElementStaticData() noexcept;

// Exact 3EB7C0 argument positions. profileArgument is preserved as the
// original seventh argument; the recovered body selects the payload profile
// from nativeCore+0x290. The nativeCore is the borrowed 0x2B8 core view:
// +4 frame length, +8 native configuration pointer, +0xD0 channel side
// pointers and +0x290 profile word. Each side pointer must reference the actual
// 3C8 side record whose first QWORD is nativeConfiguration+8, the pointer slot
// consumed by 40E180. The native configuration, its auxiliary object, its plan
// rows, all side records and the core must outlive the returned owner.
//
// This binding supports outer quality classes 0x20, 0x40 and 0x60, frameLength
// 1024, raw native profile words 2, 0x17 and 0x27, the captured sample-rate set,
// channelCount 1..8 and elementCount 1..channelCount. These are native selectors,
// not AAC AOT values; word 2 takes 40E180's short-SFB mapping branch and requires
// the auxiliary +0xB8 array plus each selected channel's initialized +0x28 short
// plan. Words 0x17/0x27 follow the native no-short-plan branch. Native element
// type 2 is unsupported; types 0,1,3,5 are accepted. For type 1, user flags at
// +0x24 and +0x28 independently control selection/refinement payloads. When the
// high-mode CPE gate is active, selection borrows the model arrays at auxiliary
// +0xB0/+0xB8, binds four captured static tables, and builds the shared SFB-derived
// context in nativeConfiguration+0x190. The owner releases that context and clears
// its slot; core, configuration, auxiliary and side data remain borrowed.
struct PsychoacousticElementToolParameters {
    std::uint32_t outerMode;
    float sampleRate;
    const void* nativeCore;
    const BitstreamEncoderLayout* layout;
    std::uint32_t frameLength;
    std::uint8_t profileArgument;
    std::uint32_t rawParameter8;
    FrameAssemblyErrorFactory createError;
    FrameAssemblyErrorReporter reportError;
};

struct OwnedPsychoacousticElementTools;

// Recovered 3EB7C0 with exact 0x40-to-0x50 record cloning and both type-1
// payload constructors. On failure, *out is null and every allocation made by
// this owner is released. The error factory and reporter must return nonnull
// errors for failure paths.
void* CreateOwnedPsychoacousticElementTools(
    OwnedPsychoacousticElementTools** out,
    const PsychoacousticElementToolParameters& parameters) noexcept;

void* GetOwnedPsychoacousticElementToolsNativeView(
    OwnedPsychoacousticElementTools* owner) noexcept;
const void* GetOwnedPsychoacousticElementToolsNativeView(
    const OwnedPsychoacousticElementTools* owner) noexcept;

void* GetOwnedPsychoacousticElementToolRecord(
    OwnedPsychoacousticElementTools* owner,
    std::uint32_t elementIndex) noexcept;
const void* GetOwnedPsychoacousticElementToolRecord(
    const OwnedPsychoacousticElementTools* owner,
    std::uint32_t elementIndex) noexcept;

// Releases only cloned rows, their type-1 payloads and the 0x18 owner header.
// All native core/configuration/auxiliary/side objects remain borrowed.
void DestroyOwnedPsychoacousticElementTools(
    OwnedPsychoacousticElementTools* owner) noexcept;

}  // namespace catb::aac::recovered

#endif
