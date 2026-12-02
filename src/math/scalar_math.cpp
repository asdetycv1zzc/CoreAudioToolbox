#include "scalar_math.h"

#include "detail/portable_numeric.h"
#include <cstring>
// #include <emmintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {

static_assert(sizeof(double) == 8);
static_assert(sizeof(int) == 4);

SqrtErrorBindings NativeSqrtErrorBindings(
    ScalarNaNHandler handleNaN,
    ScalarMathErrorHandler handleError) noexcept
{
    static constexpr char functionName[] = "sqrt";
    return {functionName, handleNaN, handleError};
}

double SqrtWithErrorHandling(double value, const SqrtErrorBindings& bindings)
{
    /* Retained SSE bit extraction:
    const __m128d input = _mm_set_sd(value);
    const std::uint64_t bits = static_cast<std::uint64_t>(
        _mm_cvtsi128_si64(_mm_castpd_si128(input)));
    */
    std::uint64_t bits;
    std::memcpy(&bits, &value, sizeof(bits));
    if ((bits & 0x7ff0000000000000ULL) == 0x7ff0000000000000ULL &&
        (bits & 0x000fffffffffffffULL) != 0) {
        return bindings.handleNaN(bits);
    }
    if ((bits & 0x8000000000000000ULL) != 0 &&
        (bits & 0x7fffffffffffffffULL) != 0) {
        return bindings.handleError(bindings.functionName, 5,
                                    0xfff8000000000000ULL, 1, 8, 0x21,
                                    value, 0.0, 1);
    }
    /* Retained SSE square root:
    return _mm_cvtsd_f64(_mm_sqrt_sd(_mm_setzero_pd(), input));
    */
    return detail::SquareRootFloat64(value);
}

}  // namespace catb::aac::recovered
