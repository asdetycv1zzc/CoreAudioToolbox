#ifndef CATB_AAC_RECOVERED_BACKEND_ZERO_PERMUTATION_H
#define CATB_AAC_RECOVERED_BACKEND_ZERO_PERMUTATION_H

#include "transform_plan.h"

namespace catb::aac::recovered {

// Original 0x1801F0230. Copies DWORD bit patterns according to signed,
// table-encoded half-lane indices. The caller supplies a compatible table and
// valid source/destination extents; no bounds checks were present in the source.
void BackendZeroPermuteCopy(
    void* source, void* destination, std::uint32_t count, void* permutationTable);

// Original 0x1801F3750. Performs the in-place DWORD exchanges driven by the
// same signed-index table representation as BackendZeroPermuteCopy.
void BackendZeroPermuteInPlace(
    void* buffer, std::uint32_t count, void* permutationTable);

// Installs only the two recovered permutation callbacks in an existing binding
// set. The table producer and all other backend callbacks remain external.
void BindRecoveredBackendZeroPermutations(
    BackendVariantZeroBindings& bindings) noexcept;

}  // namespace catb::aac::recovered

#endif
