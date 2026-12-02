#ifndef CATB_AAC_RECOVERED_PAM_INITIALIZATION_TABLES_H
#define CATB_AAC_RECOVERED_PAM_INITIALIZATION_TABLES_H

#include <cstddef>

namespace catb::aac::recovered {

inline constexpr std::size_t kPamExpandedCostTableOffset = 0x330;
inline constexpr std::size_t kPamLookupTableOffset = 0x344;
inline constexpr std::size_t kPamExpandedCostTableBytes = 0x3E8C;
inline constexpr std::size_t kPamLookupTableFloats = 0x2000;

// Populates the two constructor tables at owner+0x330 and owner+0x344.
// The expanded table is an owned zeroed 0x3E8C-byte allocation; the lookup
// table is the 8192-float sequence produced by the original four-lane power
// kernel and the original 0x180637500 exponent vector. Returns false only when
// the expanded allocation cannot be made. `owner` must point to a zeroed native
// 0x8348-byte owner allocation.
bool InitializePamInitializationTables(void* owner) noexcept;

// Releases the expanded table allocation and clears its owner slot. The inline
// lookup table has no separate allocation and is cleared as part of owner
// destruction.
void DestroyPamInitializationTables(void* owner) noexcept;

}  // namespace catb::aac::recovered

#endif
