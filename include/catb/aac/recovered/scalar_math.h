#ifndef CATB_AAC_RECOVERED_SCALAR_MATH_H
#define CATB_AAC_RECOVERED_SCALAR_MATH_H

#include <cstdint>

namespace catb::aac::recovered {

using ScalarNaNHandler = double (*)(std::uint64_t bits);
using ScalarMathErrorHandler = double (*)(
    const char* functionName,
    int operation,
    std::uint64_t resultBits,
    int argument4,
    int argument5,
    int argument6,
    double input,
    double secondInput,
    int argument9);

struct SqrtErrorBindings {
    const char* functionName;
    ScalarNaNHandler handleNaN;
    ScalarMathErrorHandler handleError;
};

// These handlers preserve the original 0x1803CA494 and 0x1803CA238 boundaries.
// Native binding supplies only the captured function-name string, not handlers.
SqrtErrorBindings NativeSqrtErrorBindings(
    ScalarNaNHandler handleNaN,
    ScalarMathErrorHandler handleError) noexcept;
double SqrtWithErrorHandling(double value, const SqrtErrorBindings& bindings);

}  // namespace catb::aac::recovered

#endif
