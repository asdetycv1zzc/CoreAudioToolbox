#include "tns_scalar_math.h"

#include <cstdint>
#include <cstring>
#include <limits>

#include "detail/portable_numeric.h"
#include <cfenv>
// #include <emmintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(double) == sizeof(std::uint64_t),
              "TNS native scalar kernels require 64-bit doubles");
static_assert(std::numeric_limits<double>::is_iec559,
              "TNS native scalar kernels require IEEE-754 doubles");

constexpr std::uint64_t kSignBit = 0x8000000000000000ULL;
constexpr std::uint64_t kMagnitudeMask = 0x7fffffffffffffffULL;
constexpr std::uint64_t kOneBits = 0x3ff0000000000000ULL;  // Native 0x180633408.
constexpr std::uint64_t kUnsupportedBits = 0x7ff8000000000000ULL;

// Exact low/high DWORD pairs from the shared read-only capture batch.
// Native 0x180725360 + 8*i: pi/2 tail, the rational coefficients, -pi/2.
constexpr std::uint64_t kAsinBits[] = {
    0x3c91a62633145c07ULL,
    0x3f0951665d321061ULL,
    0x3f51e5f887a62135ULL,
    0x3fac28d390c29690ULL,
    0x3fbb1a422982ce76ULL,
    0x3fcd1e4180029834ULL,
    0x3fd1a2bec1b7ef59ULL,
    0x3fdc7b297e269eacULL,
    0x3fee324ab418f78dULL,
    0x3ff5d6b12001f228ULL,
    0x40062021571dccfcULL,
    0x400a4646f903cdeaULL,
    0xbff921fb54442d18ULL,
};
constexpr std::uint64_t kAsinHalfBits = 0x3fe0000000000000ULL;  // 0x180635460.
constexpr std::uint64_t kAsinTwoBits = 0x4000000000000000ULL;   // 0x180635468.
constexpr std::uint64_t kAsinSignMask = 0x8000000000000000ULL;  // 0x180635170.
constexpr std::uint64_t kAsinUpperBits = 0x3fe921fb54442d18ULL; // 0x180704520.
constexpr std::uint64_t kAsinPositiveEndpointBits =
    0x3ff921fb54442d18ULL;                                   // 0x180704530.

// Four native split terms at 0x180724e40 + 0x10*i; only low QWORDs are used.
constexpr std::uint64_t kSineSplitBits[] = {
    0x3ff921fb54400000ULL,
    0x3dd0b4611a626331ULL,
    0x3dd0b4611a600000ULL,
    0x3ba3198a2e037073ULL,
};
constexpr std::uint64_t kSineOneBits = 0x3ff0000000000000ULL;  // 0x180724e80.
constexpr std::uint64_t kSineScaleBits = 0x3fe45f306dc9c883ULL; // 0x180724ed0.
constexpr std::uint64_t kSineHalfBits = 0x3fe0000000000000ULL; // 0x180724ed8.
constexpr std::uint64_t kSineTinyThresholdBits =
    0x3e40000000000000ULL;                                  // 0x180724ee8.
constexpr std::uint64_t kSineDirectThresholdBits =
    0x3fe921fb54442d18ULL;                                  // 0x180724ef8.
constexpr std::uint64_t kSineInlineThresholdBits =
    0x411e848000000000ULL;                                  // 0x180724f00.
constexpr std::uint64_t kSineTinyScaleBits =
    0x3fefffffffffffffULL;                                  // 0x180724f18.

// 0x180728650 + 0x10*i. The last coefficient is the separate 6a0/8 capture.
constexpr std::uint64_t kSineBits[] = {
    0xbfc5555555555555ULL,
    0x3f81111111110bb3ULL,
    0xbf2a01a019e83e5cULL,
    0x3ec71de3796cde01ULL,
    0xbe5ae600b42fdfa7ULL,
    0x3de5e0b2f9a43bb8ULL,
};

std::uint64_t rawBits(const double value) noexcept
{
    std::uint64_t bits;
    std::memcpy(&bits, &value, sizeof(bits));
    return bits;
}

double rawDouble(const std::uint64_t bits) noexcept
{
    double value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

#if 0  // Retained SSE scalar helpers.
double add(const double left, const double right) noexcept
{
    return _mm_cvtsd_f64(_mm_add_sd(_mm_set_sd(left), _mm_set_sd(right)));
}

double subtract(const double left, const double right) noexcept
{
    return _mm_cvtsd_f64(_mm_sub_sd(_mm_set_sd(left), _mm_set_sd(right)));
}

double multiply(const double left, const double right) noexcept
{
    return _mm_cvtsd_f64(_mm_mul_sd(_mm_set_sd(left), _mm_set_sd(right)));
}

double divide(const double left, const double right) noexcept
{
    return _mm_cvtsd_f64(_mm_div_sd(_mm_set_sd(left), _mm_set_sd(right)));
}

double squareRoot(const double value) noexcept
{
    const __m128d input = _mm_set_sd(value);
    return _mm_cvtsd_f64(_mm_sqrt_sd(input, input));
}

#endif

double add(double left, double right) noexcept
{
    return detail::AddFloat64(left, right);
}
double subtract(double left, double right) noexcept
{
    return detail::SubtractFloat64(left, right);
}
double multiply(double left, double right) noexcept
{
    return detail::MultiplyFloat64(left, right);
}
double divide(double left, double right) noexcept
{
    return detail::DivideFloat64(left, right);
}
double squareRoot(double value) noexcept
{
    return detail::SquareRootFloat64(value);
}

#if 0  // Retained SSE floating-point status update.
// The finite asin tiny/endpoint exits explicitly set status 0x20. Preserve
// the SSE sticky flag without changing the caller's rounding or mask bits.
// The Windows CRT's separate x87 bookkeeping is outside this value interface.
void markAsinInexact() noexcept
{
    _mm_setcsr(_mm_getcsr() | _MM_EXCEPT_INEXACT);
}
#endif

void markAsinInexact() noexcept
{
    (void)std::feraiseexcept(FE_INEXACT);
}

// Raw low QWORDs at 0x1807285f0 + 0x10*i from the existing 176-byte
// capture. The second QWORD of each original aligned slot is padding.
constexpr std::uint64_t kCosineBits[] = {
    0x3fa5555555555555ULL,
    0xbf56c16c16c16967ULL,
    0x3efa01a019f4ec91ULL,
    0xbe927e4fa17f667bULL,
    0x3e21eeb690382eecULL,
    0xbda907db47258aa7ULL,
};

// The two polynomial blocks and z^3 are rounded separately in the original
// genuine C. Keep this grouping instead of replacing it with one Horner chain.
double evaluateOddPolynomial(const double head, const double tail,
                             const double square, const bool withTail) noexcept
{
    double upper = multiply(rawDouble(kSineBits[5]), square);
    double lower = multiply(rawDouble(kSineBits[2]), square);
    double squareCubed = multiply(square, square);
    upper = add(upper, rawDouble(kSineBits[4]));
    squareCubed = multiply(squareCubed, square);
    upper = multiply(upper, square);
    const double headCubed = multiply(head, square);
    lower = add(lower, rawDouble(kSineBits[1]));
    lower = multiply(lower, square);
    upper = add(upper, rawDouble(kSineBits[3]));
    double tailScale = 0.0;
    if (withTail)
        tailScale = multiply(square, rawDouble(kSineHalfBits));
    upper = multiply(upper, squareCubed);
    lower = add(lower, rawDouble(kSineBits[0]));
    if (withTail)
        tailScale = multiply(tailScale, tail);
    upper = add(upper, lower);
    double correction = multiply(headCubed, upper);
    if (withTail) {
        correction = subtract(correction, tailScale);
        return add(add(tail, correction), head);
    }
    return add(head, correction);
}

double evaluateCosinePolynomial(const double head, const double tail,
                                const double square) noexcept
{
    const double tailProduct = multiply(tail, head);
    double roundedScale = multiply(rawDouble(kSineHalfBits), square);
    double upper = multiply(rawDouble(kCosineBits[5]), square);
    double lower = multiply(rawDouble(kCosineBits[2]), square);
    roundedScale = subtract(roundedScale, rawDouble(kSineOneBits));
    double squareCubed = multiply(square, square);
    upper = add(upper, rawDouble(kCosineBits[4]));
    lower = add(lower, rawDouble(kCosineBits[1]));
    roundedScale = add(roundedScale, rawDouble(kSineOneBits));
    squareCubed = multiply(squareCubed, square);
    upper = multiply(upper, square);
    lower = multiply(lower, square);
    double secondScale = multiply(square, rawDouble(kSineHalfBits));
    upper = add(upper, rawDouble(kCosineBits[3]));
    lower = add(lower, rawDouble(kCosineBits[0]));
    const double squareSquared = multiply(square, square);
    double correction = subtract(roundedScale, secondScale);
    upper = multiply(upper, squareCubed);
    lower = add(lower, upper);
    secondScale = subtract(secondScale, rawDouble(kSineOneBits));
    correction = subtract(correction, tailProduct);
    lower = multiply(lower, squareSquared);
    lower = add(lower, correction);
    return subtract(lower, secondScale);
}

}  // namespace

double EvaluateTnsFiniteAsinSelectorZero(const double input) noexcept
{
    const std::uint64_t inputBits = rawBits(input);
    const std::uint64_t magnitudeBits = inputBits & kMagnitudeMask;
    if (magnitudeBits > kOneBits)
        return rawDouble(kUnsupportedBits);

    const int exponent = static_cast<int>(magnitudeBits >> 52) - 0x3ff;
    if (exponent < -28) {
        markAsinInexact();
        return input;
    }
    if (exponent >= 0) {
        const std::uint64_t resultBits = (inputBits & kSignBit) == 0
            ? kAsinPositiveEndpointBits : kAsinBits[12];
        markAsinInexact();
        return rawDouble(resultBits);
    }

    const double magnitude = rawDouble(magnitudeBits);
    double square;
    double root = 0.0;
    if (exponent < -1) {
        square = multiply(magnitude, magnitude);
    } else {
        square = multiply(subtract(rawDouble(kOneBits), magnitude),
                          rawDouble(kAsinHalfBits));
        root = squareRoot(square);
    }

    // Native 0x180725368..0x1807253b8 numerator/denominator stages.
    double numerator = multiply(square, rawDouble(kAsinBits[1]));
    double denominator = multiply(square, rawDouble(kAsinBits[4]));
    numerator = add(numerator, rawDouble(kAsinBits[2]));
    denominator = subtract(denominator, rawDouble(kAsinBits[8]));
    numerator = multiply(numerator, square);
    denominator = multiply(denominator, square);
    numerator = subtract(numerator, rawDouble(kAsinBits[3]));
    denominator = add(denominator, rawDouble(kAsinBits[10]));
    numerator = multiply(numerator, square);
    denominator = multiply(denominator, square);
    numerator = add(numerator, rawDouble(kAsinBits[6]));
    denominator = subtract(denominator, rawDouble(kAsinBits[11]));
    numerator = multiply(numerator, square);
    denominator = multiply(denominator, square);
    numerator = subtract(numerator, rawDouble(kAsinBits[7]));
    denominator = add(denominator, rawDouble(kAsinBits[9]));
    numerator = multiply(numerator, square);
    numerator = add(numerator, rawDouble(kAsinBits[5]));
    numerator = multiply(numerator, square);
    const double ratio = divide(numerator, denominator);

    double result;
    if (exponent < -1) {
        result = add(multiply(ratio, magnitude), magnitude);
    } else {
        const double rootHigh = rawDouble(rawBits(root) & 0xffffffff00000000ULL);
        const double rootHighSquare = multiply(rootHigh, rootHigh);
        const double rootSum = add(rootHigh, root);
        const double squareResidual = subtract(square, rootHighSquare);
        const double correction = divide(squareResidual, rootSum);
        double lowPart = rawDouble(kAsinBits[0]);
        const double twiceRoot = multiply(root, rawDouble(kAsinTwoBits));
        const double twiceCorrection = add(correction, correction);
        const double twiceRootHigh = multiply(rootHigh, rawDouble(kAsinTwoBits));
        double tail = multiply(twiceRoot, ratio);
        lowPart = subtract(lowPart, twiceCorrection);
        const double upper = rawDouble(kAsinUpperBits);
        tail = subtract(tail, lowPart);
        const double highPart = subtract(upper, twiceRootHigh);
        tail = subtract(tail, highPart);
        result = subtract(upper, tail);
    }
    if ((inputBits & kSignBit) != 0)
        result = rawDouble(rawBits(result) ^ kAsinSignMask);
    return result;
}

double EvaluateTnsReducedSineSelectorZero(const double input) noexcept
{
    const std::uint64_t inputBits = rawBits(input);
    const std::uint64_t magnitudeBits = inputBits & kMagnitudeMask;
    if (magnitudeBits >= kSineInlineThresholdBits)
        return rawDouble(kUnsupportedBits);

    if (magnitudeBits < kSineDirectThresholdBits) {
        if (magnitudeBits <= kSineTinyThresholdBits) {
            // The result of this original MULSD/ADDSD is unused, but its SSE
            // status effects are observable. Return the untouched input bits.
            volatile double statusOnly = add(
                multiply(input, rawDouble(kSineTinyScaleBits)),
                rawDouble(kSineOneBits));
            (void)statusOnly;
            return input;
        }
        const double square = multiply(input, input);
        return evaluateOddPolynomial(input, 0.0, square, false);
    }

    const double magnitude = rawDouble(magnitudeBits);
    const double scaled = add(multiply(magnitude, rawDouble(kSineScaleBits)),
                              rawDouble(kSineHalfBits));
    // These conversions truncate and widen exactly as the original packed
    // double/int instructions; they do not use the MXCSR integer rounding mode.
    /* Retained CVTTPD2DQ/CVTSD2SI conversion:
    const __m128i quadrantIntegers = _mm_cvttpd_epi32(_mm_set_sd(scaled));
    const std::uint32_t quadrant = static_cast<std::uint32_t>(
        _mm_cvtsi128_si32(quadrantIntegers));
    const double integerValue = _mm_cvtsd_f64(_mm_cvtepi32_pd(quadrantIntegers));
    */
    const std::int32_t truncatedQuadrant = detail::TruncateDoubleToInt32(scaled);
    const std::uint32_t quadrant = static_cast<std::uint32_t>(truncatedQuadrant);
    const double integerValue = static_cast<double>(truncatedQuadrant);
    const double firstProduct = multiply(rawDouble(kSineSplitBits[0]), integerValue);
    double residual = subtract(magnitude, firstProduct);
    double partialTail = multiply(rawDouble(kSineSplitBits[1]), integerValue);
    double head = subtract(residual, partialTail);
    const std::uint64_t exponentGap = (magnitudeBits >> 52) -
        ((rawBits(head) & kMagnitudeMask) >> 52);
    if ((exponentGap & kSignBit) == 0 && exponentGap > 15) {
        const double previousResidual = residual;
        const double thirdProduct = multiply(rawDouble(kSineSplitBits[2]), integerValue);
        double fourthProduct = multiply(rawDouble(kSineSplitBits[3]), integerValue);
        residual = subtract(residual, thirdProduct);
        double correction = subtract(previousResidual, residual);
        correction = subtract(correction, thirdProduct);
        fourthProduct = subtract(fourthProduct, correction);
        head = subtract(residual, fourthProduct);
        partialTail = fourthProduct;
    }
    const double tail = subtract(subtract(residual, head), partialTail);
    const double square = multiply(head, head);
    double result;
    if ((quadrant & 1u) == 0)
        result = evaluateOddPolynomial(head, tail, square, true);
    else
        result = evaluateCosinePolynomial(head, tail, square);
    const std::uint32_t inputSign = static_cast<std::uint32_t>(inputBits >> 63);
    if ((((quadrant >> 1) ^ inputSign) & 1u) != 0)
        result = subtract(0.0, result);
    return result;
}

}  // namespace catb::aac::recovered
