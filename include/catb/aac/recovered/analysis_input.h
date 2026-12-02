#ifndef CATB_AAC_RECOVERED_ANALYSIS_INPUT_H
#define CATB_AAC_RECOVERED_ANALYSIS_INPUT_H

#include <cstddef>
#include <cstdint>

namespace catb::aac::recovered {

inline constexpr std::uint32_t kAnalysisInputSamples = 1024;
inline constexpr std::uint32_t kAnalysisInputSegmentSamples = 128;
inline constexpr std::uint32_t kAnalysisInputRingSamples = 2112;

// The first 0x40 bytes consumed by 412940/412730. Names describe the
// arithmetic uses; no frequency-domain threshold interpretation is assigned.
struct AnalysisInputConfiguration {
    float peakRatios[4];                  // +00: 4/2/1-segment and PCM ratios
    float peakDecays[3];                  // +10
    std::uint32_t flags;                  // +1c: bit 0 flag tracks, bit 1 extra FIR
    float flagRatios[3];                  // +20
    float envelopeRatio;                 // +2c
    float flagDecays[3];                  // +30
    float envelopeDecay;                 // +3c
};

struct AnalysisInputRing {
    std::uint32_t capacity;
    std::uint32_t position;
    std::uint32_t word08;
    std::uint32_t reserved0c;
    float* samples;
};

// The original 0x8c-byte 417B50 object. Reserved bytes are not consumed by
// the recovered input path. The factory initializes the observed fields only.
struct AnalysisInputDecisionState {
    std::uint16_t groupTriggers[12];       // +00
    std::uint16_t groupAttributes[12];     // +18
    std::uint16_t carriedMarkers;          // +30
    std::uint8_t reserved32[2];
    std::uint32_t previousSequence;        // +34, committed after pair reconciliation
    std::uint8_t previousTrigger;          // +38
    std::uint8_t reserved39[3];
    std::uint32_t word3c;
    std::uint8_t byte40;
    std::uint8_t carryLastGroup;           // +41
    std::uint8_t reserved42[0x26];
    std::uint32_t word68;
    std::int32_t words6c[7];
    std::uint32_t word88;
};

struct AnalysisInputPeakTrack {
    float history[4];
    float current;
};

// Native-compatible 3F9DC0 channel, including buffers subsequently consumed
// by the analysis phase. The factory owns every backing allocation separately.
struct AnalysisInputChannel {
    float primaryCoefficients[4];         // +000
    float secondaryCoefficients[4];       // +010
    float primaryDelay[4];                // +020
    float secondaryDelay[4];              // +030
    float envelopeHistory[8];             // +040
    std::int32_t envelopeHistoryIndex;     // +060
    AnalysisInputPeakTrack peaks[3];       // +064
    AnalysisInputPeakTrack flagPeaks[3];   // +0a0
    AnalysisInputPeakTrack pcmPeaks[3];    // +0dc
    float pcmHistory[4];                  // +118
    std::int32_t envelopeHold;             // +128
    float envelope;                       // +12c
    std::uint8_t disableDecision;          // +130
    std::uint8_t extraAnalysisBank;        // +131
    std::uint8_t reserved132[6];
    AnalysisInputRing* ring;               // +138
    float* samples;                       // +140, 1024 samples read before append
    float* transformed;                   // +148
    float* alternateTransformed;          // +150, may alias +148
    float* segmentInputs[8][2];           // +158, eight pairs of 128-sample slices
    float* segmentInputStorage;            // +1d8, 1024/2048 floats plus eight bytes
    float* plane1e0;                      // +1e0
    float* segmentPlanes[8];              // +1e8, slices of +228
    float* plane228;                      // +228
    std::uint32_t requestedShape;          // +230
    std::uint32_t shapeControl;            // +234
    std::uint8_t windowFlag;               // +238
    std::uint8_t reserved239[3];
    std::uint32_t currentShape;            // +23c, consumed by the analysis phase
    std::uint16_t currentMarkers;          // +240
    std::uint8_t reserved242[6];
    AnalysisInputDecisionState* decision;  // +248, null when decision is disabled
    std::uint16_t segmentFlags[32];        // +250
};

struct AnalysisInputPair {
    std::int32_t firstChannel;
    std::int32_t secondChannel;
};

static_assert(sizeof(AnalysisInputConfiguration) == 0x40);
static_assert(offsetof(AnalysisInputConfiguration, flags) == 0x1c);
static_assert(offsetof(AnalysisInputConfiguration, envelopeDecay) == 0x3c);
static_assert(sizeof(AnalysisInputRing) == 0x18);
static_assert(offsetof(AnalysisInputRing, samples) == 0x10);
static_assert(sizeof(AnalysisInputDecisionState) == 0x8c);
static_assert(offsetof(AnalysisInputDecisionState, previousSequence) == 0x34);
static_assert(offsetof(AnalysisInputDecisionState, carryLastGroup) == 0x41);
static_assert(offsetof(AnalysisInputDecisionState, word68) == 0x68);
static_assert(sizeof(AnalysisInputPeakTrack) == 0x14);
static_assert(sizeof(AnalysisInputChannel) == 0x290);
static_assert(offsetof(AnalysisInputChannel, envelopeHistory) == 0x40);
static_assert(offsetof(AnalysisInputChannel, peaks) == 0x64);
static_assert(offsetof(AnalysisInputChannel, flagPeaks) == 0xa0);
static_assert(offsetof(AnalysisInputChannel, pcmPeaks) == 0xdc);
static_assert(offsetof(AnalysisInputChannel, envelope) == 0x12c);
static_assert(offsetof(AnalysisInputChannel, disableDecision) == 0x130);
static_assert(offsetof(AnalysisInputChannel, ring) == 0x138);
static_assert(offsetof(AnalysisInputChannel, samples) == 0x140);
static_assert(offsetof(AnalysisInputChannel, transformed) == 0x148);
static_assert(offsetof(AnalysisInputChannel, segmentInputs) == 0x158);
static_assert(offsetof(AnalysisInputChannel, segmentInputStorage) == 0x1d8);
static_assert(offsetof(AnalysisInputChannel, plane1e0) == 0x1e0);
static_assert(offsetof(AnalysisInputChannel, segmentPlanes) == 0x1e8);
static_assert(offsetof(AnalysisInputChannel, plane228) == 0x228);
static_assert(offsetof(AnalysisInputChannel, currentShape) == 0x23c);
static_assert(offsetof(AnalysisInputChannel, currentMarkers) == 0x240);
static_assert(offsetof(AnalysisInputChannel, decision) == 0x248);
static_assert(offsetof(AnalysisInputChannel, segmentFlags) == 0x250);
static_assert(sizeof(AnalysisInputPair) == 8);

// Optional host replay of measured native power-buffer addresses modulo 32.
// -1 retains the native 16-byte allocator contract without constraining phase.
struct AnalysisPowerAlignment {
    std::int32_t longModulo32 = -1;
    std::int32_t shortModulo32 = -1;
};

struct AnalysisInputChannelConfiguration {
    std::uint32_t rawArgument4;           // 3F9DC0 arg4; raw threshold word, unit unproven
    std::int32_t processingMode;           // supported observed values: 0x20/0x40/0x60
    std::uint8_t disableDecision;
    std::uint8_t extraAnalysisBank;
    AnalysisPowerAlignment powerAlignment{};
};

struct OwnedAnalysisInputChannel;

// 3F9DC0 / 412450 / 417980 / 417AE0 / 417B50, restricted to 1024/128.
// Host status: -8 null out, -6 unsupported mode, -9 allocation failure.
// The out pointer changes only on success. +140 is deliberately not cleared;
// the first input call supplies its real ring samples before analysis uses it.
std::int32_t CreateOwnedAnalysisInputChannel(
    OwnedAnalysisInputChannel** out,
    const AnalysisInputChannelConfiguration& configuration) noexcept;
AnalysisInputChannel* GetOwnedAnalysisInputChannel(
    OwnedAnalysisInputChannel* owner) noexcept;
const AnalysisInputChannel* GetOwnedAnalysisInputChannel(
    const OwnedAnalysisInputChannel* owner) noexcept;
void DestroyOwnedAnalysisInputChannel(OwnedAnalysisInputChannel* owner) noexcept;

// Original 3F9A10 with 40A640's CPU-selected four-tap filter. Positive selector
// uses 40A440, including its quartet loads for in-place secondary filtering.
// The native layout and finite sample domain below applies to both entries.
std::uint64_t ProcessAnalysisInputFrames(
    AnalysisInputChannel* const* channels, std::int32_t channelCount,
    std::uint64_t sampleCount, const float* planarPcm,
    std::uint8_t enableDecision, const AnalysisInputConfiguration* configuration,
    std::int32_t processingMode, const AnalysisInputPair* const* pairs,
    std::int32_t pairCount, std::uint32_t* sequences,
    const std::uint8_t* channelFlags, std::int32_t cpuSelector) noexcept;

// Original 3F9A10 and its actual selector-zero callees, with all eleven argument
// positions retained. Preconditions: channelCount 0..8, sampleCount low DWORD
// == 1024, finite samples/configuration/history and finite intermediates,
// channels created above (or equivalent native layouts with ring positions at
// multiples of 64), channel-planar PCM, valid pair indices, and valid reached
// configuration/sequence/flag storage. A channel
// with a null +248 decision pointer must have a nonzero channelFlags byte,
// exactly as required by the original final sequence-commit loop.
// currentShape remains a separate +23c field for the subsequent analysis phase.
std::uint64_t ProcessAnalysisInputFramesSelectorZero(
    AnalysisInputChannel* const* channels, std::int32_t channelCount,
    std::uint64_t sampleCount, const float* planarPcm,
    std::uint8_t enableDecision, const AnalysisInputConfiguration* configuration,
    std::int32_t processingMode, const AnalysisInputPair* const* pairs,
    std::int32_t pairCount, std::uint32_t* sequences,
    const std::uint8_t* channelFlags) noexcept;

}  // namespace catb::aac::recovered

#endif
