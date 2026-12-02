#ifndef CATB_AAC_RECOVERED_PAM_WORK_PREPARATION_H
#define CATB_AAC_RECOVERED_PAM_WORK_PREPARATION_H

#include <cstdint>

namespace catb::aac::recovered {

// Original 3FCC80: produces lengths/offsets, row metadata and the two PAM work
// planes from the side record written by 3FA9F0. The work's sample pointer at
// offset zero is retained. info and *sideRecord provide the original descriptor
// pointer tables; channel provides +23C and +248. The eighth native argument is
// unused. The caller supplies valid native storage (<=120 entries, <=8 rows).
// Scaling and clears explicitly use the recovered selector-zero primitives.
// The optional source at work+BC8 and pointers at +BB8/+BC0 are written in the
// original order; later element processing may replace the null special source.
std::uint64_t PreparePamWorkDescriptor(
    void* work, const void* info, std::uint8_t enableFlag, const void* channel,
    const void* sideRecord, std::uint64_t metadataPointer, std::int32_t blockType,
    std::uint64_t unusedArgument, std::uint8_t flag);

// Original 3FD3A0. Copies raw sample words in grouped band/run order, then
// clears the unwritten tail. repeatCounts has at most eight group entries;
// all computed source/destination ranges and header widths must be valid.
void ReorderPamGroupedSampleWords(
    const void* savedSamples, std::int32_t headerCount,
    const std::uint16_t* headerRunLengths, std::int32_t groupCount,
    const std::int32_t* repeatCounts, std::int32_t totalSamples,
    void* destination);

// Original 3FD2C0. The physical row stride remains the initial columnCount as
// zero-only trailing columns are removed. Floating comparison counts NaNs as
// nonzero and treats either sign of zero as zero, as in the native scan.
std::int32_t TrimPamZeroTailBands(
    std::int32_t columnCount, std::uint32_t rowCount,
    const std::int32_t* sampleCounts, const std::int32_t* sampleOffsets,
    const float* samples) noexcept;

// Actual 3E2DC0 finalization fragment: type2 saves the sample words and calls
// the grouped reordering with the original fixed 1024-word destination length;
// every type then computes and publishes work+5D0. shortDescriptor is the native
// ushort descriptor (count at +2, run lengths at +6), used only for type2.
// Type2 requires work+5C4==1024 and a 1024-word destination allocation.
std::int32_t FinalizePamWorkDescriptor(
    void* work, const std::uint16_t* shortDescriptor);

// Actual common-window pair fragment following finalization: set both enable
// bytes and give both works the greater active-column count. Call only when the
// native pair flag at +8 selects this branch.
void FinalizePamCommonWindowWorkPair(void* firstWork, void* secondWork) noexcept;

}  // namespace catb::aac::recovered

#endif
