#ifndef CATB_AAC_RECOVERED_AAC_FRAME_PROCESSING_H
#define CATB_AAC_RECOVERED_AAC_FRAME_PROCESSING_H

#include "frame_assembly.h"

#include <cstdint>

namespace catb::aac::recovered {

struct AacFrameProcessingBindings {
    FrameAssemblyErrorFactory createError;
    FrameAssemblyErrorReporter reportError;
    // Cached 7F8940 selector derived from the explicit native home-slot DWORD.
    // Despite the legacy field name this is not the FFT backend selector.
    std::int32_t pamCpuSelector = 0;
};

// Runs the supported ordinary 3E2DC0 path. nativeCore and nativeToolState are
// the owned 2B8 core view and 3EB7C0 tool view; caller-owned input and borrowed
// resources must remain valid throughout the call. The supported domain is
// frame length 1024, one or two channels, quality class 0x20/0x40/0x60, raw
// profile word 2, cutoff >= 2, with optional native TNS objects created by
// tns_state. Requested TNS records and plans must meet the tns_processing numeric
// and storage contract.
// The 0x60 path also snapshots eligible PCM/history before channel analysis,
// selects/commits window shapes, and reruns the primary analysis if a shape
// changes. This wiring does not validate the final encoder output or decoder
// compatibility. The TNS analysis, paired processing and analysis-plane
// filtering run before model-source powers are produced. Pair state and pair
// flags remain supported. Both callbacks must be nonnull and use the host's
// normal error-object/reporting contract. Errors use only the supplied callbacks.
void* ProcessAacAnalysisFrameSelectorZero(
    void* nativeCore, const void* nativeToolState, const float* planarPcm,
    std::uint8_t enableDecision, std::int32_t processingMode,
    std::uint32_t cutoff, const AacFrameProcessingBindings& bindings) noexcept;

}  // namespace catb::aac::recovered

#endif
