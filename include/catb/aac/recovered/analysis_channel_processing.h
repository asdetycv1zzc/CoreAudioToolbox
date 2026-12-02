#ifndef CATB_AAC_RECOVERED_ANALYSIS_CHANNEL_PROCESSING_H
#define CATB_AAC_RECOVERED_ANALYSIS_CHANNEL_PROCESSING_H

#include "analysis_input.h"
#include "analysis_window.h"

#include <cstdint>

namespace catb::aac::recovered {

// Actual ordinary-mode analysis portion of 3E2DC0, after input/sequence choice
// and before the later channel tools and model-source power planes. It performs
// the additional eight-segment analysis when needed, preserves the primary
// history around that pass, writes the type-2 samples back, and then runs the
// primary full analysis with the original half-scale copies.
//
// Controlled domain: 1024/128, 1..8 channels, sequence codes 0..3, shapes 0..1,
// valid backend-zero unscaled analysis states and native-compatible channels.
// The output-domain choice is captured from channel zero, as in the caller;
// every channel's allocation must support that same choice. secondaryAnalysis
// is required for channels whose extraAnalysisBank byte is nonzero. The mode
// 0x60 snapshot/shape-search/rerun portion is available in the separate entry
// below and is dispatched by ProcessAacAnalysisFrameSelectorZero for class 0x60;
// it is not performed by this ordinary-mode entry.
//
// extraAnalysisUsed has one byte per channel. Transform/preparation statuses
// are deliberately ignored, retaining the original caller's behavior. This
// function consumes real sequence decisions; it does not select fixed windows.
void AnalyzeInputChannelBuffersSelectorZero(
    AnalysisInputChannel* const* channels,
    std::uint32_t channelCount,
    const std::uint32_t* sequenceCodes,
    const std::uint8_t* channelFlags,
    AnalysisWindowState* primaryAnalysis,
    AnalysisWindowState* secondaryAnalysis,
    std::uint8_t* extraAnalysisUsed, std::int32_t auxiliarySelector = 0);

// Original 3E4440 shape decision for 1024 samples and one or two channels.
// Automatic shapeControl=4 inspects the first 512 coefficients of each output
// plane; controls 0/1 select a fixed shape. Updates requestedShape and windowFlag
// without committing currentShape. Sequence codes must be 0..3; all inspected
// samples and intermediate energies must be finite. Returns 0 on success, -8
// for null storage or -6 for unsupported counts/control/sequence; rejects the
// whole input before changing any channel.
std::int32_t SelectAnalysisWindowShapesSelectorZero(
    AnalysisInputChannel* const* channels,
    std::uint32_t channelCount,
    const std::uint32_t* sequenceCodes) noexcept;

// Class-0x60 analysis portion of 3E2DC0: snapshots eligible channels, executes
// the ordinary analysis, selects/commits shapes, and restores/reanalyzes every
// eligible channel when any sequence-0/3 shape changes. Includes the original
// half-scale output writes. Caller supplies valid backend-zero analysis states
// with a 1024-sample full transform, matching channel capacity, previousShape,
// history and output storage. This entry does not run TNS, the psychoacoustic
// model, or the optimized PAM loop required for a complete class-0x60 frame.
// Returns 0 or the same admission errors as the shape selector.
std::int32_t AnalyzeInputChannelBuffersWithShapeSearchSelectorZero(
    AnalysisInputChannel* const* channels,
    std::uint32_t channelCount,
    const std::uint32_t* sequenceCodes,
    const std::uint8_t* channelFlags,
    AnalysisWindowState* primaryAnalysis,
    AnalysisWindowState* secondaryAnalysis,
    std::uint8_t* extraAnalysisUsed, std::int32_t auxiliarySelector = 0);

}  // namespace catb::aac::recovered

#endif
