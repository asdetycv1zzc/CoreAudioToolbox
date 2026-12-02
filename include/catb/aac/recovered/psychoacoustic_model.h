#ifndef CATB_AAC_RECOVERED_PSYCHOACOUSTIC_MODEL_H
#define CATB_AAC_RECOVERED_PSYCHOACOUSTIC_MODEL_H

#include <cstddef>
#include <cstdint>

namespace catb::aac::recovered {

// Exact raw constants read by 0x180403380 and its direct numeric callees.
// Address-based field names deliberately avoid assigning unproved semantics.
// The captured lookup span is exactly 64 DWORDs at 0x1807F8B40..0x1807F8C3F;
// it does not assert that neighboring data belongs to the native array.
struct PsychoacousticModelStaticData {
    const std::uint32_t* encodedFloatWords;
    std::size_t encodedFloatWordCount;

    std::uint32_t word_18063c7a0;
    std::uint32_t word_18063c7a4;
    std::uint32_t word_18063c7a8;
    std::uint32_t word_18063c7ac;
    std::uint32_t word_18063b7dc;
    std::uint32_t word_18063c798;
    std::uint32_t word_180635b7c;
    std::uint32_t word_1806374c8;
    std::uint32_t word_180636920;
    std::uint32_t word_18063aed8;
    std::uint32_t word_1806372a8;
    std::uint32_t word_1806372b0;
    std::uint32_t word_18063b73c;
    std::uint32_t word_18063aeb4;
    std::uint32_t words_18063c7b0_to_18063c7cc[8];

    std::uint32_t word_18063c6d4;
    std::uint32_t word_18063c79c;
    std::uint32_t word_18063f600;
    std::uint32_t word_18063f608;
    std::uint32_t word_1806370d8;
    std::uint32_t word_180636948;
};

// Original 0x18001E1E0 selector-zero implementation for mode-one accumulation.
// It preserves the 32-lane float fold, 1024-sample chunks, alignment prefix,
// and native tail grouping. Returns -8 for null buffers, -6 for a signed
// nonpositive count, and 0 after writing the sum.
std::int32_t SumPsychoacousticFloatRangeSelectorZero(
    const float* values, std::uint32_t count, float* output) noexcept;

// Native 002360 with mode=1, dispatched through central vDSP backend 0/6.
std::int32_t SumPsychoacousticFloatRange(
    const float* values, std::uint32_t count, float* output) noexcept;

const PsychoacousticModelStaticData& GetNativePsychoacousticModelStaticData() noexcept;
const std::uint32_t* NativePsychoacousticEncodedFloatWords() noexcept;
std::size_t NativePsychoacousticEncodedFloatWordCount() noexcept;

// Original 0x18040AB00. The result is the exact encoded DWORD, not a
// logarithm or power approximation supplied by the host. Inputs must produce
// a table index within the captured encodedFloatWords extent.
std::uint32_t ConvertPsychoacousticFloatToEncodedWord(
    float value, const PsychoacousticModelStaticData& staticData) noexcept;
void ConvertPsychoacousticFloatArrayToEncodedWords(
    const float* source, std::uint32_t* destination, std::int32_t count,
    const PsychoacousticModelStaticData& staticData) noexcept;

// Original 0x180403380 native six-argument entry. The third argument is
// retained for ABI compatibility but is unused by the body. `parameters` must
// be fully initialized by InitializeOwnedPsychoacousticParameters; `blockState`
// must be the native-compatible state returned by
// GetOwnedPsychoacousticBlockState. Their pointer tables and sample buffers
// must remain valid for the call.
//
// 1..52 long bands and 1..15 short bands. Every native range/edge must lie
// within its backing sample/band domain; ranges reduced by selector-zero must
// have positive length. Values passed through 0x18040AB00 must be finite and
// compute a table index in 0..63. Block type 2 takes the eight-row path; other
// native block types take the ordinary path. `processingMode` is signed and
// values at or below 0x20 clear the channel flag word at +0x240. The function
// returns zero on its complete path and mutates channel/state. Parameter tables
// are caller-owned; captured static table/data words are bound by this module.
std::uint64_t ComputePsychoacousticBlockValues(
    void* channel,
    std::int32_t blockType,
    std::uint64_t unusedNativeN,
    void* parameters,
    void* blockState,
    std::int32_t processingMode) noexcept;

}  // namespace catb::aac::recovered

#endif
