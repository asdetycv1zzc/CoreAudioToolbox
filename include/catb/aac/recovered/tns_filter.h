#ifndef CATB_AAC_RECOVERED_TNS_FILTER_H
#define CATB_AAC_RECOVERED_TNS_FILTER_H

#include <cstdint>

namespace catb::aac::recovered {

// The native F1 constructor uses an eight-wide short-count limit for selectors
// 5/6 and a four-wide limit for selectors 0..4. Selector zero's direct FIR
// reduces across coefficients; positive selectors accumulate taps per output.
// The direct TNS domain has coefficientCount 1..13 and count <=1024.
void ApplyTnsForwardFilterForSelector(
    float* samples, std::int32_t count, const float* polynomial,
    std::int32_t coefficientCount, std::int32_t cpuSelector) noexcept;

// Fixed selector-zero forward TNS filtering. polynomial[0] is the leading
// unity coefficient and coefficientCount is effectiveOrder + 1 (1..13).
// The samples are filtered in place; polynomial is borrowed only for this
// call. Private filter state is constructed, processed and destroyed before
// returning, matching the caller's three ignored-status operations. count is
// a positive selected band span, at most 1024 samples for a long window or 128
// for a short window. Inputs must be finite; no external delay line or CRT
// error callback is used. Other filter formats, orders and spans are outside
// this entry point's contract.
void ApplyTnsForwardFilterSelectorZero(
    float* samples, std::int32_t count, const float* polynomial,
    std::int32_t coefficientCount) noexcept;

}  // namespace catb::aac::recovered

#endif
