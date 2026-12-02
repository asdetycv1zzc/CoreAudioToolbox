#ifndef CATB_AAC_RECOVERED_AAC_ENCODER_CONFIGURATION_H
#define CATB_AAC_RECOVERED_AAC_ENCODER_CONFIGURATION_H

#include "aac_encoder_state.h"

#include <cstddef>
#include <cstdint>

namespace catb::aac::recovered {

struct AacRateControlRequest;
struct QaacRateControlRequest;
struct AacRateControlSettings;
struct AacTvbrConfiguration;

struct OriginalInitializationOptions {
    std::uint16_t shortOption;       // Original argument 3 (WORD).
    std::uint32_t integerOptionA;    // Original argument 4 (DWORD bits).
    std::uint32_t integerOptionB;    // Original argument 5 (DWORD bits).
    std::uint32_t integerOptionC;    // Original argument 6 (DWORD bits).
    std::uint32_t integerOptionD;    // Original argument 7 (DWORD bits).
    std::uint32_t integerOptionE;    // Original argument 8 (DWORD bits).
    std::uint64_t opaqueOption;      // Original argument 9 (QWORD bits).
};

struct AacEncoderConfigurationView {
    const void* configuration;
    std::size_t configurationBytes;
    std::size_t informationBytes;
    std::uint16_t shortOption;
    std::uint32_t integerOptionA;
    std::uint32_t integerOptionB;
    std::uint32_t integerOptionC;
    std::uint32_t integerOptionD;
    std::uint32_t integerOptionE;
    std::uint64_t opaqueOption;
};

// Value projection of 0x1803D4320 into the owned-state constructor inputs.
// The channel arrays and element pointer table are local storage; the pointed-to
// element records remain borrowed from the caller's original configuration.
struct AacEncoderConfigurationMapping {
    std::uint32_t layoutWord00;
    std::int32_t channelCount;
    std::int32_t elementCount;
    std::uint32_t layoutWord0c;
    const BitstreamElementRecord* elementPointers[2];
    PsychoacousticConfigurationInput psychoacoustics;
    std::uint64_t modelOptions;
    BitstreamEncoderParameters bitstream;
    std::uint16_t outerWord114;
    std::uint32_t outerWord128;
    std::int32_t channelWords80[2];
    std::int32_t channelWordsA0[2];
    std::uint32_t unusedCreateStateOption10;
    std::uint8_t unusedCreateStateOption19;
    std::uint32_t unusedCreateStateOption20;
};

// Builds one default AAC-LC element: SCE for mono and CPE for stereo. The
// record storage and pointer slot are caller-owned and must outlive the layout.
// layoutWord0c and per-channel TNS requests remain explicit inputs.
bool BuildDefaultAacLcElementLayout(
    std::uint32_t channelCount,
    std::uint32_t layoutWord0c,
    bool requestTnsChannel0,
    bool requestTnsChannel1,
    BitstreamElementRecord* record,
    const BitstreamElementRecord** elementPointer,
    BitstreamEncoderLayout* layout) noexcept;

// Native AACEncoder factory defaults (3DB7E0 -> 3DCC90 -> 3EDAF0).
// Stereo uses adaptive common-window mode 2 and MS selection; quality >=64
// enables refinement, and per-channel bitrate >12000 enables native TNS.
// Explicit-layout construction above remains available without these defaults.
bool BuildNativeQaacAacLcElementLayout(
    std::uint32_t channelCount,
    std::uint32_t layoutWord0c,
    std::uint32_t perChannelBitsPerSecond,
    std::uint32_t nativeCodecQuality,
    BitstreamElementRecord* record,
    const BitstreamElementRecord** elementPointer,
    BitstreamEncoderLayout* layout) noexcept;

// Translates the original 0x1803D4320 inputs without selecting or inventing
// encoder presets. Descriptor+0x28 is normalized from canonical AAC mono/stereo
// AudioChannelLayoutTags to the internal selector; other selector values are
// preserved through 11. The descriptor must cover bytes [0, 0x40); its information
// pointer must cover bytes [0, 0x2c). The owned constructor's existing domain
// limits this projection to one or two channels and one or two elements.
// Returns 0 on success, -8 for a null output, or -6 for an invalid/unsupported
// view. On failure, *out is zeroed.
std::int32_t MapAacEncoderConfiguration(
    const AacEncoderConfigurationView& view,
    AacEncoderConfigurationMapping* out) noexcept;

// Build the owner inputs after mapping. These helpers rebind pointers to the
// mapping's internal arrays, so the mapping may be copied or moved before use.
BitstreamEncoderLayout MakeMappedAacEncoderLayout(
    const AacEncoderConfigurationMapping& mapping) noexcept;
AacEncoderStateParameters MakeMappedAacEncoderStateParameters(
    const AacEncoderConfigurationMapping& mapping) noexcept;

// Consumes the original native configuration synchronously. The configuration
// descriptor, its information block, element pointer table, and element records
// must remain readable until this function returns; owned state clones the
// records before publishing success. `options` are original arguments 3..9 in
// ABI order, not AAC presets. On failure, *out is null when out is nonnull.
void* CreateOwnedAacEncoderFromConfiguration(
    OwnedAacEncoderState** out,
    const void* nativeConfiguration,
    const OriginalInitializationOptions& options,
    const AacEncoderHostErrors& errors);

// As above, then synchronizes a resolved CBR, ABR, or CVBR mode before owner
// construction. The standard QAAC `brat` path truncates the selected double to
// UInt32 bps and seeds the controller target with that value; the helper maps it
// to field0DCValue and the per-channel psychoacoustic target for mono/stereo.
// This fixed-rate entry rejects TVBR; use the general rate-control entry for
// the recovered standard LC TVBR path. On failure, *out is null when nonnull.
void* CreateOwnedAacEncoderFromConfigurationWithFixedRateControl(
    OwnedAacEncoderState** out,
    const void* nativeConfiguration,
    const OriginalInitializationOptions& options,
    const AacRateControlSettings& rateControl,
    const AacEncoderHostErrors& errors);

// Overload for callers that have the controller-derived target separately
// from the selected property bitrate. The value is passed as bits per second;
// it overrides the default `brat`-derived target and maps to
// bitstream.field0DCValue and, divided by mono/stereo channel count, to
// psychoacoustics.rawArgument4.
void* CreateOwnedAacEncoderFromConfigurationWithFixedRateControl(
    OwnedAacEncoderState** out,
    const void* nativeConfiguration,
    const OriginalInitializationOptions& options,
    const AacRateControlSettings& rateControl,
    std::int32_t frameBudgetTargetBitsPerSecond,
    const AacEncoderHostErrors& errors);

// Applies resolved CBR, ABR, CVBR, or standard LC TVBR settings before owner
// construction, within the owned native quality class 0x20/0x40/0x60 domain.
// High-mode CPE selection builds the captured static tables and shared SFB context
// when the native rate/sample-rate gate activates. TVBR uses the recovered quality/
// rate/target tables for the 1024-sample mono/stereo path with default controller
// flags and rejects a request that would change the mapped sample rate. Use
// ResolveAacDefaultTvbrConfiguration before resampling input.
void* CreateOwnedAacEncoderFromConfigurationWithRateControl(
    OwnedAacEncoderState** out,
    const void* nativeConfiguration,
    const OriginalInitializationOptions& options,
    const AacRateControlSettings& rateControl,
    const AacEncoderHostErrors& errors);

// Resolves a QAAC rate-control request, checks its channel count against the
// mapped configuration, then applies CBR, ABR, CVBR, or standard LC TVBR.
void* CreateOwnedAacEncoderFromConfigurationWithRateControlRequest(
    OwnedAacEncoderState** out,
    const void* nativeConfiguration,
    const OriginalInitializationOptions& options,
    const AacRateControlRequest& rateControl,
    const AacEncoderHostErrors& errors);

// QAAC-option entry point: maps -q 0..2 and derives sample rate/channel count
// from the original native configuration before resolving CBR/ABR/CVBR/TVBR.
void* CreateOwnedAacEncoderFromConfigurationWithQaacRateControlRequest(
    OwnedAacEncoderState** out,
    const void* nativeConfiguration,
    const OriginalInitializationOptions& options,
    const QaacRateControlRequest& rateControl,
    const AacEncoderHostErrors& errors);

// Builds mono/stereo AAC-LC AudioValueRanges from the captured native +0xb0
// bounds and +0xd0 mapper, then applies the QAAC mode and -q policy. The request's
// availableBitRates fields are not read by this entry point.
void* CreateOwnedAacEncoderFromConfigurationWithCapturedQaacRateControlRequest(
    OwnedAacEncoderState** out,
    const void* nativeConfiguration,
    const OriginalInitializationOptions& options,
    const QaacRateControlRequest& rateControl,
    const AacEncoderHostErrors& errors);

// Uses QAAC's default AAC-LC -V90/-q2 request. It still rejects TVBR sample-rate
// caps requiring resampling and any high-mode CPE state whose shared data is absent.
void* CreateOwnedAacEncoderFromConfigurationWithQaacDefaultAacLcTvbr(
    OwnedAacEncoderState** out,
    const void* nativeConfiguration,
    const OriginalInitializationOptions& options,
    const AacEncoderHostErrors& errors);

// Fixed-rate QAAC variant for an independently recovered native frame-budget
// target. The explicit target overrides the mapped brat target; TVBR is rejected.
void* CreateOwnedAacEncoderFromConfigurationWithQaacFixedRateRequest(
    OwnedAacEncoderState** out,
    const void* nativeConfiguration,
    const OriginalInitializationOptions& options,
    const QaacRateControlRequest& rateControl,
    std::int32_t frameBudgetTargetBitsPerSecond,
    const AacEncoderHostErrors& errors);

// Resolves a QAAC fixed-rate request whose channelCount must match the mapped
// configuration; a bits/sample request must also match its sample rate. It maps
// the resolved `brat` value to the frame-budget and per-channel targets for the
// standard mono/stereo controller path. TVBR is rejected.
void* CreateOwnedAacEncoderFromConfigurationWithFixedRateRequest(
    OwnedAacEncoderState** out,
    const void* nativeConfiguration,
    const OriginalInitializationOptions& options,
    const AacRateControlRequest& rateControl,
    const AacEncoderHostErrors& errors);

// Resolves a QAAC fixed-rate request before applying it. Its mono/stereo
// channelCount must match the mapped native configuration; a bits-per-sample
// request must also use that configuration's sample rate. The explicit target
// overrides the standard target mapped from the selected `brat` rate; TVBR
// requests are rejected.
void* CreateOwnedAacEncoderFromConfigurationWithFixedRateRequest(
    OwnedAacEncoderState** out,
    const void* nativeConfiguration,
    const OriginalInitializationOptions& options,
    const AacRateControlRequest& rateControl,
    std::int32_t frameBudgetTargetBitsPerSecond,
    const AacEncoderHostErrors& errors);

// TVBR alternative for callers that explicitly resample LPCM themselves. Resolves
// the effective output sample rate from the original configuration, creates the
// owned encoder with that rate, and returns the selected target/quality. The
// caller must use AacLpcmResampler from the original to the returned sample rate;
// this factory does not consume audio samples. Existing strict factories continue
// to reject a rate-changing TVBR request.
void* CreateOwnedAacEncoderFromConfigurationWithTvbrSampleRate(
    OwnedAacEncoderState** out,
    const void* nativeConfiguration,
    const OriginalInitializationOptions& options,
    const AacRateControlSettings& rateControl,
    AacTvbrConfiguration* selectedConfiguration,
    const AacEncoderHostErrors& errors);

// QAAC-default -V90/-q2 variant of the explicit resampling factory above.
void* CreateOwnedAacEncoderFromConfigurationWithQaacDefaultAacLcTvbrAtSelectedRate(
    OwnedAacEncoderState** out,
    const void* nativeConfiguration,
    const OriginalInitializationOptions& options,
    AacTvbrConfiguration* selectedConfiguration,
    const AacEncoderHostErrors& errors);

}  // namespace catb::aac::recovered

#endif
