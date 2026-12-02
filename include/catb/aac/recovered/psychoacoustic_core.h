#ifndef CATB_AAC_RECOVERED_PSYCHOACOUSTIC_CORE_H
#define CATB_AAC_RECOVERED_PSYCHOACOUSTIC_CORE_H

#include "analysis_input.h"
#include "analysis_window.h"
#include "bitstream_encoder_state.h"
#include "psychoacoustic_pam_bridge.h"

#include <cstddef>
#include <cstdint>

namespace catb::aac::recovered {

inline constexpr std::size_t kPsychoacousticCoreNativeBytes = 0x2B8;

// Original channel numbering fragment of 3E4AC0. The layout records must be
// writable independent copies. Types 0/3 consume one channel, type 1 consumes
// two, and type 5 consumes none. Other record words are retained. The declared
// channel count must match the resulting count; invalid input changes nothing.
std::int32_t AssignPsychoacousticLayoutChannels(
    BitstreamEncoderLayout& layout) noexcept;

struct PsychoacousticCoreResources {
    const BitstreamEncoderLayout* layout;
    void* configuration;
    AnalysisInputChannel* const* channels;
    void* const* modelBlocks;
    PamSidePayloadRecord* const* sideRecords;
    void* const* workDescriptors;
    // The requested 400190 tools are borrowed: use an actual metadata object
    // for a nonzero source flag (+14, or paired +2C/+30); otherwise use null.
    void* const* optionalChannelMetadata;
    AnalysisWindowState* primaryAnalysis;
    AnalysisWindowState* secondaryAnalysis;
    AnalysisInputConfiguration* inputConfiguration;
    std::int32_t processingMode;
    std::int32_t profileWord;
};

struct OwnedPsychoacousticCore;

// Establishes the original 2B8 core layout, pairing records, group-key routing
// and candidate-work resources from 3E4AC0/3E5540/3FCB20/3FD240. Layout channel
// numbering must already match AssignPsychoacousticLayoutChannels. Configuration,
// channels, initialized numeric blocks, side/work records, analysis objects and
// input configuration are borrowed and must outlive the core. Their established
// sample/source aliases are retained.
//
// Supports 1024 samples, 1..8 channels, quality class 0x20/0x40/0x60 and raw
// profile words 2/17/27 (hex 0x02/0x17/0x27, without equating these words to
// an AAC object type).
// Paired flags are read as the original low bytes; their enabled paths allocate
// actual B50 pair state, two side records and secondary BD0 works/sample arrays.
// The transform pointers at +268/+270 are the recovered typed processing views;
// this host object does not install target virtual dispatch entry points.
// Returns 0/-8(null out)/-6(invalid resources)/-9(allocation failure). Only
// success changes *out. No borrowed resource is destroyed on failure.
std::int32_t CreateOwnedPsychoacousticCore(
    OwnedPsychoacousticCore** out,
    const PsychoacousticCoreResources& resources) noexcept;

unsigned char* GetOwnedPsychoacousticCoreNativeView(
    OwnedPsychoacousticCore* owner) noexcept;
const unsigned char* GetOwnedPsychoacousticCoreNativeView(
    const OwnedPsychoacousticCore* owner) noexcept;
void DestroyOwnedPsychoacousticCore(OwnedPsychoacousticCore* owner) noexcept;

}  // namespace catb::aac::recovered

#endif
