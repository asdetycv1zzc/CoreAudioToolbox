#ifndef CATB_AAC_RECOVERED_BACKEND_ZERO_BUTTERFLY_H
#define CATB_AAC_RECOVERED_BACKEND_ZERO_BUTTERFLY_H

#include <cstdint>

namespace catb::aac::recovered {

// Original 0x1801F0330. The two caller-owned float streams are updated
// in place. coefficients is the plan-provided read-only float table; its
// required extent depends on count and is not checked here.
void BackendZeroButterflyStage(
    float* first,
    float* second,
    std::int32_t count,
    void* coefficients);

}  // namespace catb::aac::recovered

#endif
