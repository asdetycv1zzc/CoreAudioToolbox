#ifndef CATB_AAC_RECOVERED_PAM_BAND_STATISTICS_H
#define CATB_AAC_RECOVERED_PAM_BAND_STATISTICS_H

#include <cstdint>

namespace catb::aac::recovered {

// Restores the native preferred-codebook dispatcher at 0x180419940. The
// expandedCostTable must be the initialized owner+0x330 table (0x3E8C bytes).
// maximumMagnitude 0 writes zero cost/book without reading the table. Values
// must form complete four-value tuples in [-1,1] at magnitude 1 and [-2,2] at
// magnitude 2; magnitudes 3..4, 5..7 and 8..12 require complete pairs in the
// corresponding signed codebook range. Magnitudes 13..15 require complete pairs
// in [-16,16]; magnitude 16 and above require complete pairs with magnitudes
// <=8191. Negative magnitudes, incomplete groups, null output pointers, invalid
// table indices and INT_MIN escape values are outside the recovered native domain.
// For odd counts at magnitudes 13 and above, cost remains the native uncoded
// sentinel and codebookOut is left untouched.
void DispatchPamPreferredCodebookCost(
    const void* expandedCostTable,
    const std::int32_t* values,
    std::int32_t count,
    std::int32_t maximumMagnitude,
    std::uint32_t* costOut,
    std::int32_t* codebookOut);

// Produces the preferred raw coding cost for each active window-group band and
// writes the native 0x2798-byte statistics context used by the PAM cache pass.
// bandDescriptors contains three 120-DWORD planes: coefficient offsets, counts,
// and secondary offsets. quantizedChannel is the integer workspace whose values
// are addressed by offset+secondaryOffset. Requires positive groupCount,
// activeBandCount*groupCount <=120, and the native fine-grained layout where
// each active band contributes one descriptor per group. Resets the header and
// totals but preserves rows outside the active range, as native 407D30 does
// when reusing the caller's statistics context.
void PreparePamPreferredBandCostRowsSelectorZero(
    const void* expandedCostTable,
    const std::int32_t* quantizedChannel,
    const std::int32_t* bandDescriptors,
    std::int32_t searchMode,
    std::int32_t valueCount,
    std::int32_t activeBandCount,
    std::int32_t groupCount,
    void* outputGroups);

// Restores 0x180407930 and its 0x180408510 group merger. bandRecords points
// to 10-DWORD descriptors; outputGroups points to the statistics context and
// its adjacent pair-work/index-table storage. The original routines add no
// validation. Callers must provide valid native layouts and table indices, a
// nonzero divisor, valid cost/index tables at context offsets 0x2788/0x2790,
// in-range signed sample/scales indices, non-INT_MIN amplitudes for the mode
// dispatch, and scale-factor deltas in the captured -60..60 table window.
std::uint32_t BuildBandStatisticsAndAccumulateCostTotals(
    const std::int32_t* T,
    const std::int32_t* ordinaryScales,
    const std::int32_t* optionalSpecialScales,
    const std::int32_t* specialCompanion,
    std::int32_t mode,
    std::int32_t valueCount,
    std::int32_t bandCount,
    std::int32_t divisor,
    const void* bandRecords,
    void* outputGroups);

}  // namespace catb::aac::recovered

#endif
