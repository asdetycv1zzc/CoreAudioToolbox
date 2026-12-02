#ifndef CATB_AAC_RECOVERED_PAM_SEARCH_CACHE_H
#define CATB_AAC_RECOVERED_PAM_SEARCH_CACHE_H

#include "scalar_logarithm.h"

#include <cstddef>
#include <cstdint>

namespace catb::aac::recovered {

inline constexpr std::size_t kPamSearchCacheRowWords = 27;
inline constexpr std::size_t kPamSearchCacheCostWord = 12;

// Native search rows at channel+0x9380 have twelve score slots, twelve raw
// DWORD cost slots and three trailing words. The callers supply readable keys,
// source arrays and rows for every access; count is 0..120 and columns are
// 0..11. No cell outside the requested column pair is initialized here.
// Original 3EB1B0: sourceScore*weight, with scaled/(1-scaled) for a negative
// sourceScore, then copy the raw cost DWORD. Writes proceed score then cost,
// in ascending row order, retaining the native overlapping-buffer order.
void StorePamSearchCacheColumn(
    float weight, std::int32_t column, std::int32_t count,
    const std::uint8_t* keys, const float* sourceScores,
    const std::int32_t* sourceCosts, void* cache) noexcept;

// Original 3EB330. Copies score/cost DWORDs forward, without moving the three
// trailing words or converting cost representations.
void CopyPamSearchCacheColumn(
    std::int32_t sourceColumn, std::int32_t destinationColumn,
    std::int32_t count, void* cache) noexcept;

// Original 3EAE30. Uses selected cost columns from channel+0x93b0 to propagate
// value limits backward from the first positive-cost row, then forward through
// zero-cost rows. Sets changedFlags only when raising an input value. Native
// channel storage, 120-entry arrays, byte keys and selected columns must cover
// all accesses. The mode and logError policy retain ComputePamValueLimit's
// contract; the complete optimized PAM search is a separate operation.
void PropagatePamSearchValueLimits(
    std::int32_t count, void* channel, std::int32_t* values,
    std::int32_t* changedFlags, const std::int32_t* selectedColumns,
    const std::uint8_t* keys, std::uint32_t mode,
    ScalarLogErrorHandler logError);

// Original 3E6EE0/3E7420 CPU dispatch. Positive selector retains the twelve
// padded predecessors and the -100000 offsets on rows after the first. The
// packed 63DB10 pages project to the original -60..60 delta lengths, with
// 40000000 sentinels outside that span. Requires adjacent baseline differences
// in [-60,60], 1..12 candidates and the initialized finite row domain below.
std::int32_t FindPamSearchCandidatePath(
    void* channel, std::int32_t candidateCount, float scoreWeight,
    const std::int32_t* baselineScales, std::int32_t bandCount,
    std::int32_t cpuSelector) noexcept;

// Original scalar 3E6EE0, extracted for one channel. Finds the minimum-cost
// candidate path using the cached score/cost pairs and original scale-delta
// lengths. Returns the final row's chosen column; writes predecessor bytes at
// channel+0x93e0+row*108. Equal costs retain the first candidate. The caller
// supplies 1..12 candidates and 1..120 initialized rows, finite score arithmetic,
// baseline scales whose signed differences do not overflow, and every possible
// transition delta in the captured -60..60 range. Baseline storage must not
// overlap the written predecessor bytes. This entry does not backtrack or
// commit the chosen scales; those are distinct operations in the PAM parent.
std::int32_t FindPamSearchCandidatePathSelectorZero(
    void* channel, std::int32_t candidateCount, float scoreWeight,
    const std::int32_t* baselineScales, std::int32_t bandCount) noexcept;

// Backtracking portion of 3E7AE0's actual-candidate branch. Traverses the
// stored predecessor bytes from the last band, clamps each selected column to
// 9 as in the parent, adds it to values, records it in selectedColumns, and
// sets each changed flag to 1. Returns the number of zero-column choices.
// bandCount is 1..120; finalColumn and all reached predecessors are 0..11.
// Arrays must be disjoint and cover bandCount entries.
std::int32_t BacktrackPamSearchCandidatePath(
    const void* channel, std::int32_t bandCount, std::int32_t finalColumn,
    std::int32_t* values, std::int32_t* selectedColumns,
    std::int32_t* changedFlags) noexcept;

// Actual-candidate path from 3E7AE0: path selection, backtracking, physical
// change-flag initialization at channel+0x6270, zero-cost value propagation,
// and the native value-difference adjustment. Returns the pre-adjustment number
// of zero columns used by the parent's feedback flags. All contracts above and
// AdjustPamValueDifferences apply; physical rowStride*rowCount must be 0..120.
// This generates candidate values and flags; quantization, cost reevaluation,
// budget feedback and final publication remain with the complete PAM loop.
// selectedFinalColumn >=0 materializes a retained path without rerunning the
// path search, as required by the parent's bit-400 exact pass.
std::int32_t GeneratePamSearchScaleCandidateSelectorZero(
    void* channel, std::int32_t candidateCount, float scoreWeight,
    const std::uint8_t* keys, std::int32_t keyCount,
    std::int32_t* values, std::int32_t* changedFlags,
    std::int32_t* selectedColumns, std::uint32_t mode,
    ScalarLogErrorHandler logError, std::int32_t selectedFinalColumn = -1);

}  // namespace catb::aac::recovered

#endif
