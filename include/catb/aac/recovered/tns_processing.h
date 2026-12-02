#ifndef CATB_AAC_RECOVERED_TNS_PROCESSING_H
#define CATB_AAC_RECOVERED_TNS_PROCESSING_H

#include <cstdint>

namespace catb::aac::recovered {

// Original 4005B0 normalization dispatch. A positive native CPU selector uses
// 3FF340 for high quality and 3FF100 reciprocal normalization for class 0x20.
// The supported 1024/128 normalization ranges are multiples of four.
void AnalyzeTnsChannel(
    void* nativeTns, const float* samples, const void* plan,
    std::int32_t sequence, std::int32_t coefficientResolution,
    std::int32_t frameLength, std::int32_t processingMode,
    std::int32_t cpuSelector) noexcept;

// Original 4005B0 with the fixed scalar routes: quality class 0x20 uses 3FF190;
// other supported classes use the scalar fallback 3FF490. nativeTns is the
// mutable 0x15F0 native view
// supplied by tns_state. plan is the borrowed native plan whose first QWORD
// points to the band descriptor. This stage publishes each window's metric,
// coefficient resolution and reflection-coefficient workspace before the
// element/pair stage.
void AnalyzeTnsChannelSelectorZero(
    void* nativeTns, const float* samples, const void* plan,
    std::int32_t sequence, std::int32_t coefficientResolution,
    std::int32_t frameLength, std::int32_t processingMode) noexcept;

// Original 400D20, preserving all eleven argument positions. pairedTns may
// be null only on the original unpaired/control paths; savedSamples is required
// when saveSamples is nonzero. rawFlag is the original fifth argument, retained
// even though this body does not read or update it. modelParameters is the
// native numeric-parameter view (configuration+8's pointee).
//
// The caller retains the original pair order, optional first-channel restore
// and control=2 rerun. Each call borrows all storage and writes nativeTns,
// samples, and the selected savedSamples buffer in the native pass order.
void ProcessTnsChannelSelectorZero(
    void* nativeTns, const void* pairedTns, std::uint8_t saveSamples,
    std::int32_t control, std::uint8_t* rawFlag,
    float* samples, float* savedSamples, const void* plan,
    std::int32_t sequence, std::int32_t frameLength,
    const void* modelParameters) noexcept;

// Original 400BE0: apply the selected TNS records to the channel's +148/+150
// long planes or eight +158/+160 short-plane pairs. Equal plane pointers are
// processed once. This runs before the model source powers are built and
// before psychoacoustic model evaluation; it updates the same native records.
void ApplyTnsToAnalysisPlanesSelectorZero(
    void* nativeChannel, void* nativeTns, std::int32_t sequence) noexcept;

// Controlled domain for the direct recovered entry points: 1024/128, LC state
// initialized by tns_state, valid finite samples/coefficients and native plan,
// boundary, parameter and alias layouts. Scalar and packed normalization retain
// the native selector branch; packed ranges must be multiples of four.
// Orders are bounded by the constructor's thirteen-element workspaces. No routine
// owns or releases native storage.

}  // namespace catb::aac::recovered

#endif
