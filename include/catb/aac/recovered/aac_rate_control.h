#ifndef CATB_AAC_RECOVERED_AAC_RATE_CONTROL_H
#define CATB_AAC_RECOVERED_AAC_RATE_CONTROL_H

#include "aac_encoder_state.h"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace catb::aac::recovered {

// Native profile-table row: sample-rate key followed by the four candidate
// words consumed by 0x1803DA770. This API does not supply missing native tables.
struct AacNativeBitRateProfileRow {
    double sampleRate;
    std::uint32_t candidateWords[4];
};
static_assert(sizeof(AacNativeBitRateProfileRow) == 0x18);
static_assert(offsetof(AacNativeBitRateProfileRow, candidateWords) == 0x08);

// Projects 0x1803DA770 plus the LC override 0x1803DAB50 from their existing C
// exports: unsigned channel-scaled candidates, unique ordering, gap pruning,
// then conditional insertion of 28000. Layout tags are the complete native
// supported-layout metadata, not merely the selected mono/stereo output tag;
// handling those metadata words does not enable multichannel encoding.
// The sampleRate member is not used by this candidate-generation stage.
// Rejects empty inputs, invalid zero-channel tags, allocation/size failures,
// and terminal-pruning cases that would access the native sentinel as data.
// On false, *out is unchanged. These candidates are NOT AudioValueRange minima:
// native brta still filters them by rate/layout and maps them by control mode.
bool BuildAacLcNativeBitRateCandidates(
    const AacNativeBitRateProfileRow* profileRows,
    std::size_t profileRowCount,
    const std::uint32_t* supportedLayoutTags,
    std::size_t supportedLayoutTagCount,
    std::vector<std::uint32_t>* out) noexcept;

// Uses the nine rows selected by the default LC profile selector (flags=0,
// table 0x180635ba0). Layout-tag metadata must still come from the caller.
bool BuildCapturedAacLcNativeBitRateCandidates(
    const std::uint32_t* supportedLayoutTags,
    std::size_t supportedLayoutTagCount,
    std::vector<std::uint32_t>* out) noexcept;

// One 0x18-byte row consumed by the LC virtual range-bound query at +0xb0.
// The exact double sample-rate key and DWORDs at offsets +8/+c are observed.
struct AacLcNativeBitRateBoundsRow {
    double sampleRateKey;
    std::uint32_t lowerValue;
    std::uint32_t upperValue;
    std::uint32_t unused0;
    std::uint32_t unused1;
};
static_assert(sizeof(AacLcNativeBitRateBoundsRow) == 0x18);
static_assert(offsetof(AacLcNativeBitRateBoundsRow, lowerValue) == 0x08);

struct AacLcNativeBitRateBoundsOverrides {
    // Raw range-context DWORDs at offsets +0x28, +0x20 and +0x24.
    // These fields come from the native range-query context structure.
    std::uint32_t selector28;
    std::uint32_t flags20;
    std::uint32_t flags24;
    // Exact sample-rate keys from unresolved native globals at 0x180636938,
    // 0x180636940 and 0x180636930, in that order.
    double monoMaximumRateKey0;
    double monoMaximumRateKey1;
    double minimumRateKey;
};

struct AacBitRateValueRange {
    double minimum;
    double maximum;
};

// Projects the LC +0xb0 range-bound query FUN_1803DAD40. Uses an exact
// sample-rate key and native table, then applies the gated special-rate bounds.
// On a key miss, succeeds with {0,0}, as the native leaf does. These bounds are
// used to filter brta candidates; this does not map candidates through the
// separate +0xd0/mode callback or produce the complete `brta` list.
// Returns false only for invalid host pointers; leaves *out unchanged then.
bool QueryAacLcNativeBitRateBounds(
    const AacLcNativeBitRateBoundsRow* rows,
    std::size_t rowCount,
    double sampleRate,
    std::uint32_t layoutTag,
    const AacLcNativeBitRateBoundsOverrides& overrides,
    AacBitRateValueRange* out) noexcept;

struct AacLcNativeBitRateSpecialRateKeys {
    // Exact sample-rate keys from globals 0x180636938, 0x180636940,
    // and 0x180636930, respectively.
    double monoMaximumRateKey0;
    double monoMaximumRateKey1;
    double minimumRateKey;
};

inline constexpr AacLcNativeBitRateSpecialRateKeys
    kCapturedAacLcNativeBitRateSpecialRateKeys{44100.0, 48000.0, 11025.0};

// Uses the captured default LC profile rows and constructor context
// (+0x28=2, +0x20=0, +0x24=0), leaving only the three unresolved global keys.
bool QueryCapturedAacLcNativeBitRateBounds(
    double sampleRate,
    std::uint32_t layoutTag,
    const AacLcNativeBitRateSpecialRateKeys& specialRateKeys,
    AacBitRateValueRange* out) noexcept;

bool QueryCapturedAacLcNativeBitRateBounds(
    double sampleRate,
    std::uint32_t layoutTag,
    AacBitRateValueRange* out) noexcept;

// Mirrors the native brta prefilter: preserve ascending candidate order, skip
// values below the inclusive minimum and stop after the inclusive maximum.
bool FilterAacLcNativeBitRateCandidates(
    const std::uint32_t* ascendingCandidates,
    std::size_t candidateCount,
    const AacBitRateValueRange& bounds,
    std::vector<std::uint32_t>* out) noexcept;

// Builds the captured default LC candidate set, applies the native +0xb0 bounds,
// and returns candidates before the separate +0xd0 AudioValueRange mapping.
bool BuildCapturedAacLcNativeBitRateCandidatesInBounds(
    const std::uint32_t* supportedLayoutTags,
    std::size_t supportedLayoutTagCount,
    double sampleRate,
    std::uint32_t layoutTag,
    const AacLcNativeBitRateSpecialRateKeys& specialRateKeys,
    std::vector<std::uint32_t>* out) noexcept;

bool BuildCapturedAacLcNativeBitRateCandidatesInBounds(
    const std::uint32_t* supportedLayoutTags,
    std::size_t supportedLayoutTagCount,
    double sampleRate,
    std::uint32_t layoutTag,
    std::vector<std::uint32_t>* out) noexcept;

// Projects AACLowComplexityEncoder's +0xd0 candidate mapper for mono/stereo.
// The mode-specific CVBR coefficients preserve native float32 operation order.
bool MapAacLcNativeBitRateCandidateByMode(
    AacBitRateControlMode mode,
    std::uint32_t candidateBitRate,
    std::uint32_t layoutTag,
    AacBitRateValueRange* out) noexcept;

// Builds captured profile candidates, applies the +0xb0 inclusive bounds
// prefilter, then maps each retained candidate through the +0xd0 mode callback.
// supportedLayoutTags and unresolved special sample-rate keys remain explicit
// caller inputs; output is unchanged on failure.
bool BuildCapturedAacLcNativeBitRateRanges(
    const std::uint32_t* supportedLayoutTags,
    std::size_t supportedLayoutTagCount,
    double sampleRate,
    std::uint32_t layoutTag,
    AacBitRateControlMode mode,
    const AacLcNativeBitRateSpecialRateKeys& specialRateKeys,
    std::vector<AacBitRateValueRange>* out) noexcept;

// Uses the captured special sample-rate keys with caller-supplied native layout
// metadata; output is unchanged on failure.
bool BuildCapturedAacLcNativeBitRateRanges(
    const std::uint32_t* supportedLayoutTags,
    std::size_t supportedLayoutTagCount,
    double sampleRate,
    std::uint32_t layoutTag,
    AacBitRateControlMode mode,
    std::vector<AacBitRateValueRange>* out) noexcept;

inline constexpr std::uint32_t kAacLcMonoLayoutTag = 0x00640001u;
inline constexpr std::uint32_t kAacLcStereoLayoutTag = 0x00650002u;

// Mono/stereo convenience form uses both canonical AAC-LC channel-count tags
// to reproduce the captured candidate set, then returns the requested layout.
bool BuildCapturedAacLcNativeBitRateRanges(
    double sampleRate,
    std::uint32_t channelCount,
    AacBitRateControlMode mode,
    std::vector<AacBitRateValueRange>* out) noexcept;

struct AacRateControlRequest {
    AacBitRateControlMode mode;
    double value;
    std::uint32_t codecQuality;
    double sampleRate; // Hz; used only for bits-per-sample requests.
    std::uint32_t channelCount; // QAAC output channel count, limited to mono/stereo.
    // AudioValueRange::mMinimum values, in the source range order.
    const double* availableBitRates;
    std::size_t availableBitRateCount;
};

// QAAC-facing request: sample rate and channel count are taken from the mapped
// encoder configuration, while codecQualityOption is QAAC's documented -q value.
struct QaacRateControlRequest {
    AacBitRateControlMode mode;
    double value;
    std::uint32_t codecQualityOption;
    const double* availableBitRates;
    std::size_t availableBitRateCount;
};

struct AacRateControlSettings {
    AacBitRateControlMode mode;
    std::uint32_t codecQuality;
    std::uint32_t nativeQualityClass;
    // True when the fixed-rate property is present, including CoreAudio's zero
    // result when no available bitrate was found; applying that zero is rejected.
    bool hasEncodeBitRate;
    // CoreAudio accepts this as a floating-point property value.
    double encodeBitRate;
    bool hasVbrQuality;
    std::uint32_t vbrQuality;
};

inline constexpr std::uint32_t kQaacDefaultCodecQualityOption = 2;
inline constexpr double kQaacDefaultAacLcTvbrQuality = 90.0;

// Result of the standard LC controller's first TVBR selection, with no rate
// hint, no target hint, pakl=0, and default LC feature flags. The selected
// sampleRate is the rate required by downstream LPCM analysis, including when
// the native quality cap reduces the source rate.
struct AacTvbrConfiguration {
    std::int32_t sampleRate;
    std::int32_t targetBitsPerSecond;
    std::uint32_t perChannelTargetBitsPerSecond;
    std::uint16_t adjustedQuality;
};

// Selects from the captured native tables for the twelve supported source
// rates, mono/stereo and quality 0..127. Leaves *out unchanged on failure.
// This does not resample LPCM or construct a new native configuration.
bool ResolveAacDefaultTvbrConfiguration(
    const AacRateControlSettings& settings,
    std::int32_t sourceSampleRate,
    std::uint32_t channelCount,
    AacTvbrConfiguration* out) noexcept;

// Positive native output-rate hints bypass the quality cap, are validated
// against the supported rate table, and are limited to the source rate.
bool ResolveAacDefaultTvbrConfiguration(
    const AacRateControlSettings& settings,
    std::int32_t sourceSampleRate,
    std::uint32_t channelCount,
    std::int32_t sampleRateHint,
    AacTvbrConfiguration* out) noexcept;

// Projects QAAC's configAACCodec policy to CoreAudio property values. For
// CBR/ABR/CVBR, value is interpreted as bps (>=8000), kbps (>=8), or
// bits/sample (<8); zero requests the highest available bitrate. For TVBR,
// value is the VBR quality. Codec quality and VBR quality are capped at 127.
// Returns false for invalid mode/value/output or invalid inputs needed for
// bits-per-sample conversion. A missing bitrate list yields encodeBitRate=0.
bool ResolveAacRateControlSettings(
    const AacRateControlRequest& request,
    AacRateControlSettings* out) noexcept;

// Maps QAAC's -q option (0..2) through configAACCodec's `(q + 1) << 5`
// property conversion, then resolves the selected CBR/ABR/CVBR/TVBR mode.
// This is distinct from TVBR's `value`, which is its VBR quality. The output is
// unchanged when the codec-quality option or underlying request is invalid.
bool ResolveQaacRateControlSettings(
    AacBitRateControlMode mode,
    double value,
    std::uint32_t codecQualityOption,
    double sampleRate,
    std::uint32_t channelCount,
    const double* availableBitRates,
    std::size_t availableBitRateCount,
    AacRateControlSettings* out) noexcept;

// Builds native mono/stereo bit-rate ranges for fixed modes, selects their
// mMinimum values using QAAC's policy, then resolves the native mode settings.
// TVBR bypasses the bitrate list and keeps quality separate from its rate target.
bool ResolveCapturedQaacRateControlSettings(
    AacBitRateControlMode mode,
    double value,
    std::uint32_t codecQualityOption,
    double sampleRate,
    std::uint32_t channelCount,
    AacRateControlSettings* out) noexcept;

// Resolves QAAC's observed default AAC-LC properties: -V90 and -q2, which
// map to TVBR quality 90 and codec quality class 0x60. Sample-rate selection
// remains a separate step in ApplyAacRateControlSettingsToEncoderState.
bool ResolveQaacDefaultAacLcRateControlSettings(
    AacRateControlSettings* out) noexcept;

// Recovered native controller conversion used by FUN_1803d46c0. Inputs are
// the raw `pakl` value at +0x7cc, `pakf` value at +0x8c, and the caller's
// float-converted value from +0x78. Their request-level sources are not inferred
// here. The result is CVTTSS2SI of float32(uint32(pakl)) * rateValue /
// (float32(uint32(pakf)) * 1.25f). This leaf helper does not select controller
// branches or write bitstream.field0DCValue. A zero pakl returns zero;
// nonfinite/out-of-range conversions return INT64_MIN.
std::int64_t ComputeAacNativeRateControlValue(
    std::uint32_t paklValue,
    std::uint32_t pakfValue,
    float rateValue) noexcept;

// Recovered FUN_1803d4700 predicate: compares the low 32 bits of the same
// converted value to the caller's +0x7a0 minimum using unsigned >=.
bool IsAacNativeRateControlValueAtLeast(
    std::uint32_t paklValue,
    std::uint32_t pakfValue,
    float rateValue,
    std::uint32_t minimum) noexcept;

// Applies QAAC CBR/ABR/CVBR settings using the standard `brat` target mapping.
// For TVBR, applies the recovered LC default-controller selector for the
// supported 1024-sample mono/stereo path and synchronizes its target and adjusted
// quality into the owner parameters. Native quality classes 0x20/0x40/0x60 are
// mapped and applied; the owned-state constructor separately rejects high-mode
// CPE selection until its shared configuration is initialized. If TVBR selection
// would change sample rate, returns false without mutation; provide LPCM and a
// configuration at that selected rate. This static controller recovery is not
// encode/decode validation; nondefault controller flags remain unsupported.
bool ApplyAacRateControlSettingsToEncoderState(
    const AacRateControlSettings& settings,
    AacEncoderStateParameters* parameters) noexcept;

// Resolves native mono/stereo AAC-LC ranges/settings from QAAC parameters and
// applies them to the state consumed by bitstream, PAM and reservoir setup.
// The caller must supply LPCM already at the selected sample rate for TVBR.
bool ApplyCapturedQaacRateControlSettingsToEncoderState(
    AacBitRateControlMode mode,
    double value,
    std::uint32_t codecQualityOption,
    AacEncoderStateParameters* parameters) noexcept;

// Applies fixed-mode settings with a separately derived native frame target in
// bits per second, overriding the default `brat`-derived target. Maps it to
// bitstream.field0DCValue and target/channelCount to psychoacoustics.rawArgument4
// for mono/stereo. TVBR is not accepted by this overload.
bool ApplyAacRateControlSettingsToEncoderState(
    const AacRateControlSettings& settings,
    std::int32_t frameBudgetTargetBitsPerSecond,
    AacEncoderStateParameters* parameters) noexcept;

}  // namespace catb::aac::recovered

#endif
