#ifndef CATB_AAC_RECOVERED_ESCAPE_COST_H
#define CATB_AAC_RECOVERED_ESCAPE_COST_H

#include <cstdint>

namespace catb::aac::recovered {

// From 0x1804195e0. Reads coefficient pairs, including the second element of
// the final pair for an odd positive count. Coefficients must not be INT32_MIN,
// and costs must provide writable slots 1 through 11; slot 0 is preserved.
// The original routine has no range checks. The native 32-bit wrapping sums,
// escape length calculation and sentinel writes are retained.
void ComputeEscapePairCodebookCost(const std::int32_t* values,
                                  std::int32_t count, std::int32_t* costs);

}  // namespace catb::aac::recovered

#endif
