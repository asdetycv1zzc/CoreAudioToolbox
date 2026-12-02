#ifndef CATB_AAC_RECOVERED_ANALYSIS_STATE_H
#define CATB_AAC_RECOVERED_ANALYSIS_STATE_H

#include "analysis_window.h"

#include <cstdint>

namespace catb::aac::recovered {

struct OwnedAnalysisState;

// Creates the recovered 1024-sample full / 128-sample segment state for
// channel counts 1..8. Storage is owned by this library's C++ allocation
// policy; it does not reproduce the target CRT allocator or install a vtable.
// Returns 0 on success, -8 for a null output slot, -6 for an unsupported
// channel count, -9 on host allocation failure, 0x73697A65 if transform
// descriptor initialization fails, and -2 if a captured window table is absent.
// The output slot is written only after successful initialization.
std::int32_t CreateOwnedAnalysisState(
    OwnedAnalysisState** outState, std::uint32_t channelCount);

// Returns the mutable processing view. Its dimensions, history pointer, previous
// shape pointer, descriptors and coefficient pointers must not be replaced.
AnalysisWindowState* GetOwnedAnalysisWindowState(
    OwnedAnalysisState* state) noexcept;

// Returns the concrete selector-zero window multiply and region-clear bindings
// used by the recovered analysis-window primitives.
const AnalysisWindowBindings& OwnedAnalysisWindowBindings() noexcept;

// Reproduces the recovered reset: previous-shape bytes first, then history
// float samples, both set to all-zero bit patterns.
void ResetOwnedAnalysisState(OwnedAnalysisState* state) noexcept;

// Releases segment then full plan holders, previous-shape storage, history
// storage, and finally the owned wrapper. Null is a no-op.
void DestroyOwnedAnalysisState(OwnedAnalysisState* state) noexcept;

}  // namespace catb::aac::recovered

#endif
