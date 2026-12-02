#ifndef CATB_AAC_RECOVERED_SCALAR_LOGARITHM_H
#define CATB_AAC_RECOVERED_SCALAR_LOGARITHM_H

#include <cstdint>

namespace catb::aac::recovered {

using ScalarLogErrorHandler = float (*)(
    float operand, float result, std::uint32_t errorMode,
    std::uint32_t operationCode, const char* contextValue);

// Reproduces the scalar SSE path of 0x180606270. The handler is required only
// for the original zero/negative/infinity error paths and receives the
// 0x1803CA648 forwarding arguments; it must not be replaced by a no-op.
float ComputeScalarLogarithmSse(float value,
                                ScalarLogErrorHandler errorHandler);

}  // namespace catb::aac::recovered

#endif
