#ifndef CATB_AAC_RECOVERED_AAC_ENCODER_STATE_H
#define CATB_AAC_RECOVERED_AAC_ENCODER_STATE_H

#include "analysis_input.h"
#include "bitstream_encoder_state.h"
#include "psychoacoustic_configuration.h"

#include <cstdint>

namespace catb::aac::recovered {

// The native auxiliary selector is process-global and initialized once from
// the native host's caller-home-slot test. NativeProfile models the recorded
// Windows/Wine branch; explicit values seed the first cache resolution for
// controlled comparisons. This selector is independent of vDSP's CPU backend.
enum class AacAuxiliaryNumericalPolicy : std::int32_t {
    NativeProfile = -2,
    Unspecified = -1,
    Scalar = 0,
    Packed = 0x65,
};

struct AacEncoderStateParameters {
    // Selection/channel numbering is built from the private cloned layout.
    // The supplied selection pointer and channelCount are therefore not retained.
    // Remaining raw argument words are passed to the recovered configuration.
    PsychoacousticConfigurationInput psychoacoustics;
    std::uint64_t modelOptions;
    BitstreamEncoderParameters bitstream;
    std::uint16_t outerWord114;
    std::uint32_t outerWord128;
    // Original 3D3830 per-channel argument arrays copied into +80/+A0.
    const std::int32_t* channelWords80;
    const std::int32_t* channelWordsA0;
    AacAuxiliaryNumericalPolicy auxiliaryNumericalPolicy =
        AacAuxiliaryNumericalPolicy::NativeProfile;
    // Native controller +0x7e0: zero selects the quality-based rate cap.
    std::int32_t tvbrSampleRateHint = 0;
    // Host-only, per-channel measured allocation state; copied during creation.
    const AnalysisPowerAlignment* analysisPowerAlignments = nullptr;
    std::uint32_t analysisPowerAlignmentCount = 0;
};

enum class AacBitRateControlMode : std::uint16_t {
    Constant = 0,
    Average = 1,
    ConstrainedVariable = 2,
    Variable = 3,
};

// Synchronizes the mode word consumed independently by psychoacoustic and
// bitstream initialization. Target bitrate and TVBR quality remain separate
// native configuration values; this helper does not derive either one.
inline bool ApplyAacBitRateControlMode(
    AacEncoderStateParameters& parameters,
    const AacBitRateControlMode mode) noexcept
{
    const auto value = static_cast<std::uint16_t>(mode);
    if (value > static_cast<std::uint16_t>(AacBitRateControlMode::Variable))
        return false;
    parameters.psychoacoustics.rawArgument8 = value;
    parameters.bitstream.wordOption = value;
    return true;
}

struct AacEncoderHostErrors {
    FrameAssemblyErrorFactory createError;
    FrameAssemblyErrorReporter reportError;
};

struct OwnedAacEncoderState;

// Composes the recovered configuration, input channels, numerical parameters,
// workspace/blocks, window/transform states, side/work records, raw core,
// element tools, PAM state and bitstream/reservoir/writer under one lifetime.
// Native parameter identities and pointer-slot aliases are retained. Original
// mathematical tables and scalar functions are concrete defaults; these host
// callbacks supply only the error policy.
//
// Controlled admission: native quality class 0x20, 0x40, or 0x60, raw native
// profile word 2, frame length 1024, one or two channels, original supported
// sample rates, element types 0/1/3, and initialized parameter tables within the
// model's band/partition domain. For classes 0x40/0x60, CPE flag +0x24 activates
// the captured four-table selection path when its sample-rate and per-channel
// target gates pass; the owner builds the shared SFB context at configuration
// +0x190 and releases it with the element tools. Source TNS request flags
// construct actual owned 400190 objects; their native views are shared with frame
// analysis, weighting, PAM work and syntax output. Bitstream frame/rate/word
// options must agree with the configuration; its field358Value must be zero and
// field0Value must be the original value 3. Numeric helpers' finite/rounding
// preconditions still apply; construction does not establish runtime equivalence.
//
// The source layout is copied before its channel indices are assigned. All
// backing processing storage is owned by the returned object. modelOptions,
// when nonzero, must name the original readable initialization input. Both
// error callbacks must be valid and return nonnull errors on failure. Only
// success changes *out. Return value is null on success, otherwise a host error.
void* CreateOwnedAacEncoderState(
    OwnedAacEncoderState** out,
    const BitstreamEncoderLayout& layout,
    const AacEncoderStateParameters& parameters,
    const AacEncoderHostErrors& errors);

// Original outer 0x168 view: +0 core, +8 PAM owner, +10 tool collection and
// +18 bitstream state. Returned pointers remain valid until destruction.
unsigned char* GetOwnedAacEncoderOuterView(OwnedAacEncoderState* owner) noexcept;
const unsigned char* GetOwnedAacEncoderOuterView(
    const OwnedAacEncoderState* owner) noexcept;
void* GetOwnedAacEncoderAssemblyView(OwnedAacEncoderState* owner) noexcept;
// Explicit host auxiliary arithmetic choice (0 or 0x65), not a reconstructed
// constructor home-slot value. PAM owner+340 retains its positive flag.
std::int32_t GetOwnedAacEncoderPamCpuSelector(
    const OwnedAacEncoderState* owner) noexcept;
// Packet-completion portion of native 3D3E40: advance emitted-bit statistics
// and run the selected CBR/ABR/CVBR post-packet tuning branch for the next frame.
void CompleteOwnedAacEncoderPacket(
    OwnedAacEncoderState* owner, std::uint32_t packetBytes,
    std::int32_t excludedBits, const AacEncoderHostErrors& errors);
// Capacity of the owned native writer rounded to whole backing DWORDs. This
// is a sufficient output-buffer size for the complete single-block API.
std::uint32_t GetOwnedAacEncoderOutputCapacityBytes(
    const OwnedAacEncoderState* owner) noexcept;
// True when the owned bitstream assembler emits an ADTS header per access unit.
bool GetOwnedAacEncoderAdtsOutputEnabled(
    const OwnedAacEncoderState* owner) noexcept;
std::uint32_t GetOwnedAacEncoderChannelCount(
    const OwnedAacEncoderState* owner) noexcept;
// Immutable construction rate in Hz; zero for a null owner.
std::int32_t GetOwnedAacEncoderSampleRate(
    const OwnedAacEncoderState* owner) noexcept;
void DestroyOwnedAacEncoderState(OwnedAacEncoderState* owner) noexcept;

}  // namespace catb::aac::recovered

#endif
