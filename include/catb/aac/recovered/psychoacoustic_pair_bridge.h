#ifndef CATB_AAC_RECOVERED_PSYCHOACOUSTIC_PAIR_BRIDGE_H
#define CATB_AAC_RECOVERED_PSYCHOACOUSTIC_PAIR_BRIDGE_H

#include "frame_assembly.h"

#include <cstdint>

namespace catb::aac::recovered {

// Original 3E2DC0 pre-FCC80 pair fragment and direct 3FDA50/3FDF80 family.
// nativeCore is the owned 0x2B8 core view; nativeToolState is the 3EB7C0 native
// element-tool view. Pair +9, both sequences and both channel +23C words select
// the original gate. The matched type-1 selection payload supplies +1F0.
// The caller runs its per-channel PreparePamWorkDescriptor only after this
// stage, because the shared short-group repeats are consumed there.
void UpdatePsychoacousticPairGroups(
    void* nativeCore, const void* nativeToolState) noexcept;

// Original post-FCC80 pair fragment: direct 3FC810/3FB080 processing, pair side
// production, candidate-work preparation and 3E2A40 reorder/trim, then shared
// active-column counts. Call after the original per-channel FCC80 stage.
// Returns null on success; sequence mismatch clears both candidate +5B8 bytes
// before creating the original psymain.c:0x5A7 error. The host error callbacks
// must retain native nonnull failure behavior.
//
// Preconditions: N=1024, 1..8 channels, valid owned core,
// pair/tool/config/model/side/work aliases, supported block types 0..3, long
// band counts 1..52 and short counts 1..15. Every reduced source range has
// positive length. Biased log inputs and reached scalar operands are finite
// and in the existing scalar primitives' supported domains. Candidate sample
// storage has 1024 words; group counts/repeats are valid for eight short rows.
void* UpdatePsychoacousticPairModelOutputs(
    void* nativeCore, const void* nativeToolState,
    FrameAssemblyErrorFactory createError,
    FrameAssemblyErrorReporter reportError, std::int32_t cpuSelector = 0) noexcept;

}  // namespace catb::aac::recovered

#endif
