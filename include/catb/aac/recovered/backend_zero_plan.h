#ifndef CATB_AAC_RECOVERED_BACKEND_ZERO_PLAN_H
#define CATB_AAC_RECOVERED_BACKEND_ZERO_PLAN_H

#include <cstdint>

namespace catb::aac::recovered {

// Owned, bounded factory for the observed backend-zero analysis path only:
// exponent 6..10 and option 8 only; hint is stored as its raw DWORD without
// validation. This is not a general plan factory. Returns 0 on success, -8 for
// a null output slot, -9 on allocation failure, -15 for an unsupported exponent,
// and -16 for an unsupported option. The output slot is written only on success.
// Storage uses this library's C++17 64-byte aligned new/delete policy, not the
// binary's identified CRT.
std::int32_t CreateOwnedMidsizeBackendZeroPlan(
    void** outPlan,
    std::uint32_t exponent,
    std::int32_t option,
    std::int32_t hint);

// Releases only plans returned by CreateOwnedMidsizeBackendZeroPlan. Null is a
// no-op; a valid plan is marked kind 0 before its owned allocation is deleted.
void DestroyOwnedMidsizeBackendZeroPlan(void* plan);

}  // namespace catb::aac::recovered

#endif
