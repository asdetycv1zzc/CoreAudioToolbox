#include "pam_packed_power.h"

#include "detail/pam_packed_power_capture.h"
#include "detail/portable_numeric.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
// #include <emmintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {
namespace {

constexpr bool startsWith(const char* text, const char* prefix) noexcept
{
    while (*prefix != '\0') {
        if (*text++ != *prefix++)
            return false;
    }
    return true;
}

constexpr int hexadecimalDigit(char digit) noexcept
{
    if (digit >= '0' && digit <= '9')
        return digit - '0';
    if (digit >= 'a' && digit <= 'f')
        return digit - 'a' + 10;
    if (digit >= 'A' && digit <= 'F')
        return digit - 'A' + 10;
    return -1;
}

template <std::size_t WordCount>
struct CapturedWords {
    std::array<std::uint32_t, WordCount> words{};
    std::size_t count = 0;
    bool valid = false;
};

// Decode original DWORD rows while checking every row address and the
// producer's reported count. No generated files are read by this module.
template <std::size_t WordCount>
constexpr CapturedWords<WordCount> parseCapturedWords(const char* text,
                                                     std::uint64_t start) noexcept
{
    CapturedWords<WordCount> result{};
    bool reported = false;
    while (*text != '\0') {
        if (startsWith(text, "dwords              : ")) {
            text += 22;
            std::uint64_t address = 0;
            std::size_t addressDigits = 0;
            while (hexadecimalDigit(*text) >= 0) {
                address = (address << 4) |
                    static_cast<unsigned>(hexadecimalDigit(*text++));
                ++addressDigits;
            }
            if (reported || addressDigits == 0 ||
                address != start + result.count * sizeof(std::uint32_t))
                return result;
            std::size_t rowCount = 0;
            while (*text == ' ' || *text == '\t') {
                do {
                    ++text;
                } while (*text == ' ' || *text == '\t');
                if (*text == '\n' || *text == '\r' || *text == '\0')
                    break;
                std::uint32_t word = 0;
                for (unsigned digit = 0; digit < 8; ++digit) {
                    const int value = hexadecimalDigit(*text++);
                    if (value < 0)
                        return result;
                    word = (word << 4) | static_cast<unsigned>(value);
                }
                if (hexadecimalDigit(*text) >= 0 ||
                    result.count == WordCount || ++rowCount > 8)
                    return result;
                result.words[result.count++] = word;
            }
            if (rowCount == 0 || (*text != '\n' && *text != '\r' && *text != '\0'))
                return result;
        } else if (startsWith(text, "dwords reported     : ")) {
            text += 22;
            std::size_t count = 0;
            while (*text >= '0' && *text <= '9')
                count = count * 10 + static_cast<unsigned>(*text++ - '0');
            if (reported || count != WordCount || result.count != WordCount)
                return result;
            reported = true;
        }
        while (*text != '\n' && *text != '\0')
            ++text;
        if (*text == '\n')
            ++text;
    }
    result.valid = reported && result.count == WordCount;
    return result;
}

constexpr std::uint64_t kConstantsAddress = 0x18086a100ULL;
constexpr std::uint64_t kReductionAddress = 0x180869080ULL;
constexpr auto kConstants = parseCapturedWords<4468>(
    capture::kPamPackedPowerConstantsLog, kConstantsAddress);
constexpr auto kReduction = parseCapturedWords<1026>(
    capture::kPamPackedPowerReductionLog, kReductionAddress);
static_assert(kConstants.valid, "packed power constants capture is incomplete");
static_assert(kReduction.valid, "packed power reduction capture is incomplete");

constexpr char kExponentRawCapture[] = R"PAM_POWER_SMALL(address 180637500
length  16
bytes read          : 16
dwords              : 180637500 3faaaaab 3faaaaab 3faaaaab 3faaaaab
dwords reported     : 4
)PAM_POWER_SMALL";
constexpr char kReciprocalRoundingRawCapture[] = R"PAM_POWER_SMALL(address 180861000
length  16
bytes read          : 16
dwords              : 180861000 00000000 43380000 00000000 43380000
dwords reported     : 4
)PAM_POWER_SMALL";
constexpr char kExceptionRawCapture[] = R"PAM_POWER_SMALL(address 180866f00
length  208
bytes read          : 208
dwords              : 180866f00 80800000 80800000 80800000 80800000 80800000 80800000 80800000 80800000
dwords              : 180866f20 00000000 00000000 00000000 00000000 00000000 00000000 00000000 00000000
dwords              : 180866f40 feffffff feffffff feffffff feffffff feffffff feffffff feffffff feffffff
dwords              : 180866f60 00000000 00000000 00000000 00000000 00000000 00000000 00000000 00000000
dwords              : 180866f80 7f800000 7f800000 7f800000 7f800000 7f800000 7f800000 7f800000 7f800000
dwords              : 180866fa0 00000000 00000000 00000000 00000000 00000000 00000000 00000000 00000000
dwords              : 180866fc0 7fffffff 7fffffff 7fffffff 7fffffff
dwords reported     : 52
)PAM_POWER_SMALL";
constexpr char kZeroMultiplierRawCapture[] = R"PAM_POWER_SMALL(address 18086eccc
length  4
bytes read          : 4
dwords              : 18086eccc 3f800000
dwords reported     : 1
)PAM_POWER_SMALL";
constexpr auto kExponentCapture = parseCapturedWords<4>(
    kExponentRawCapture, 0x180637500ULL);
constexpr auto kReciprocalRoundingCapture = parseCapturedWords<4>(
    kReciprocalRoundingRawCapture, 0x180861000ULL);
constexpr auto kExceptionCapture = parseCapturedWords<52>(
    kExceptionRawCapture, 0x180866f00ULL);
constexpr auto kZeroMultiplierCapture = parseCapturedWords<1>(
    kZeroMultiplierRawCapture, 0x18086ecccULL);
static_assert(kExponentCapture.valid && kReciprocalRoundingCapture.valid &&
              kExceptionCapture.valid && kZeroMultiplierCapture.valid,
              "packed power small captures are incomplete");
constexpr auto kExponentWords = kExponentCapture.words;
constexpr auto kReciprocalRoundingWords = kReciprocalRoundingCapture.words;
constexpr auto kExceptionWords = kExceptionCapture.words;
constexpr std::uint32_t kZeroMultiplierWord = kZeroMultiplierCapture.words[0];

double doubleFromWords(const std::uint32_t* words) noexcept
{
    double value;
    std::memcpy(&value, words, sizeof(value));
    return value;
}

double doubleFromBits(const std::uint64_t bits) noexcept
{
    double value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

std::uint64_t doubleBits(const double value) noexcept
{
    std::uint64_t bits;
    std::memcpy(&bits, &value, sizeof(bits));
    return bits;
}

std::uint32_t floatBits(const float value) noexcept
{
    std::uint32_t bits;
    std::memcpy(&bits, &value, sizeof(bits));
    return bits;
}

float floatFromBits(const std::uint32_t bits) noexcept
{
    float value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

#if 0  // Retained SSE2 packed helpers; scalar equivalents are below.
__m128i loadWordVector(const std::uint32_t* words) noexcept
{
    __m128i value;
    std::memcpy(&value, words, sizeof(value));
    return value;
}

__m128i constantVector(std::uint64_t address) noexcept
{
    return loadWordVector(kConstants.words.data() +
        static_cast<std::size_t>((address - kConstantsAddress) / 4));
}

__m128d constantPair(std::uint64_t address) noexcept
{
    return _mm_castsi128_pd(constantVector(address));
}

double doubleFromWords(const std::uint32_t* words) noexcept
{
    double value;
    std::memcpy(&value, words, sizeof(value));
    return value;
}

// The native gather uses a byte offset taken directly from bits 40..63 of
// each rounded reciprocal; it does not recompute a logarithm or an index.
__m128d reductionPair(__m128d reciprocal) noexcept
{
    std::array<std::uint64_t, 2> bits{};
    std::memcpy(bits.data(), &reciprocal, sizeof(reciprocal));
    const std::uint64_t firstAddress = 0x180461080ULL + (bits[0] >> 40);
    const std::uint64_t secondAddress = 0x180461080ULL + (bits[1] >> 40);
    const std::size_t first = static_cast<std::size_t>(
        (firstAddress - kReductionAddress) / 4);
    const std::size_t second = static_cast<std::size_t>(
        (secondAddress - kReductionAddress) / 4);
    return _mm_set_pd(doubleFromWords(kReduction.words.data() + second),
                      doubleFromWords(kReduction.words.data() + first));
}

__m128d originalDoubleExponents(__m128d values) noexcept
{
    const __m128i fields = _mm_srli_epi64(_mm_castpd_si128(values), 52);
    return _mm_cvtepi32_pd(_mm_shuffle_epi32(fields, 0xd8));
}

// Genuine two-XMM-argument decompilation of 0x1805F7110, C54..123.
// Each multiplication and addition is a separate SSE2 operation, including
// the precomputed delta squared used by the original cubic correction.
__m128d logarithmTimesExponent(__m128d base, __m128d exponent) noexcept
{
    const __m128d normalized = _mm_or_pd(
        _mm_and_pd(base, constantPair(0x18086a140ULL)),
        constantPair(0x18086a180ULL));
    __m128 normalizedFloats = _mm_cvtpd_ps(normalized);
    normalizedFloats = _mm_movelh_ps(normalizedFloats, normalizedFloats);
    const __m128d reciprocalEstimate = _mm_cvtps_pd(_mm_rcp_ps(normalizedFloats));
    const __m128d rounding = _mm_castsi128_pd(
        loadWordVector(kReciprocalRoundingWords.data()));
    const __m128d reciprocal = _mm_sub_pd(
        _mm_add_pd(reciprocalEstimate, rounding), rounding);
    const __m128d delta = _mm_sub_pd(_mm_mul_pd(normalized, reciprocal),
                                    constantPair(0x18086a280ULL));
    const __m128d aboveThreshold = _mm_cmplt_pd(
        constantPair(0x18086a340ULL), reciprocal);
    const __m128d bias = _mm_or_pd(
        _mm_and_pd(aboveThreshold, constantPair(0x18086a380ULL)),
        constantPair(0x18086a3c0ULL));
    const __m128d exponentContribution = _mm_mul_pd(
        _mm_sub_pd(originalDoubleExponents(base), bias),
        constantPair(0x18086a400ULL));
    const __m128d deltaSquared = _mm_mul_pd(delta, delta);
    const __m128d coefficient = _mm_add_pd(
        _mm_mul_pd(constantPair(0x18086a100ULL), delta),
        constantPair(0x18086a120ULL));
    __m128d logarithm = _mm_add_pd(delta, _mm_mul_pd(coefficient, deltaSquared));
    logarithm = _mm_add_pd(logarithm, reductionPair(reciprocal));
    logarithm = _mm_add_pd(logarithm, exponentContribution);
    return _mm_mul_pd(logarithm, exponent);
}

__m128d exponentialTablePair(__m128i maskedIndices) noexcept
{
    std::array<std::uint64_t, 2> indices{};
    std::memcpy(indices.data(), &maskedIndices, sizeof(maskedIndices));
    const std::size_t first = static_cast<std::uint32_t>(indices[0]);
    const std::size_t second = static_cast<std::uint16_t>(indices[1]);
    constexpr std::size_t tableStart =
        static_cast<std::size_t>((0x18086a500ULL - kConstantsAddress) / 4);
    return _mm_set_pd(
        doubleFromWords(kConstants.words.data() + tableStart + second * 2),
        doubleFromWords(kConstants.words.data() + tableStart + first * 2));
}

// C124..196: the integer exponent adjustment is added to the double bit
// pattern, before the final current-rounding conversion back to float.
__m128d powerResultPair(__m128d logarithmPower) noexcept
{
    const __m128d scaled = _mm_mul_pd(constantPair(0x18086e540ULL), logarithmPower);
    const __m128d rounding = constantPair(0x18086e580ULL);
    const __m128d rounded = _mm_add_pd(
        _mm_sub_pd(scaled, constantPair(0x18086e5c0ULL)), rounding);
    const __m128d residual = _mm_sub_pd(scaled, _mm_sub_pd(rounded, rounding));
    const __m128d scaledResidual = _mm_mul_pd(residual, constantPair(0x18086e600ULL));
    const __m128i roundedBits = _mm_castpd_si128(rounded);
    const __m128d table = exponentialTablePair(_mm_and_si128(
        roundedBits, constantVector(0x18086e640ULL)));
    const __m128d approximation = _mm_add_pd(_mm_mul_pd(scaledResidual, table), table);
    const __m128i exponentBits = _mm_slli_epi64(_mm_srli_epi64(roundedBits, 11), 52);
    return _mm_castsi128_pd(_mm_add_epi64(_mm_castpd_si128(approximation), exponentBits));
}

unsigned exceptionalLanes(__m128 bases, __m128 exponents,
                          __m128d lowerPower, __m128d upperPower) noexcept
{
    const __m128i adjustedBases = _mm_sub_epi32(_mm_castps_si128(bases),
        loadWordVector(kExceptionWords.data()));
    const __m128i baseLimit = loadWordVector(kExceptionWords.data() + 0x40 / 4);
    const __m128i baseMask = _mm_or_si128(
        _mm_cmpgt_epi32(adjustedBases, baseLimit),
        _mm_cmpeq_epi32(adjustedBases, baseLimit));
    const __m128i exponentMagnitudes = _mm_and_si128(_mm_castps_si128(exponents),
        loadWordVector(kExceptionWords.data() + 0xc0 / 4));
    const __m128i exponentLimit = loadWordVector(kExceptionWords.data() + 0x80 / 4);
    const __m128i exponentMask = _mm_or_si128(
        _mm_cmpgt_epi32(exponentMagnitudes, exponentLimit),
        _mm_cmpeq_epi32(exponentMagnitudes, exponentLimit));
    const __m128i highPowerWords = _mm_castps_si128(_mm_shuffle_ps(
        _mm_castpd_ps(lowerPower), _mm_castpd_ps(upperPower), 0xdd));
    const __m128i powerMask = _mm_cmpgt_epi32(_mm_and_si128(
        highPowerWords, constantVector(0x18086e680ULL)),
        constantVector(0x18086e6c0ULL));
    return static_cast<unsigned>(_mm_movemask_ps(_mm_castsi128_ps(_mm_or_si128(
        _mm_or_si128(baseMask, exponentMask), powerMask))));
}

#endif

double constantDouble(const std::uint64_t address, const unsigned lane) noexcept
{
    const std::size_t wordIndex = static_cast<std::size_t>(
        (address - kConstantsAddress) / sizeof(std::uint32_t)) + lane * 2u;
    return doubleFromWords(kConstants.words.data() + wordIndex);
}

std::uint32_t constantWord(const std::uint64_t address,
                           const unsigned wordLane) noexcept
{
    const std::size_t wordIndex = static_cast<std::size_t>(
        (address - kConstantsAddress) / sizeof(std::uint32_t)) + wordLane;
    return kConstants.words[wordIndex];
}

std::int32_t signedWord(const std::uint32_t bits) noexcept
{
    std::int32_t value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

double reductionScalar(const double reciprocal) noexcept
{
    const std::uint64_t address = 0x180461080ULL + (doubleBits(reciprocal) >> 40);
    const std::size_t wordIndex = static_cast<std::size_t>(
        (address - kReductionAddress) / sizeof(std::uint32_t));
    return doubleFromWords(kReduction.words.data() + wordIndex);
}

std::int32_t originalDoubleExponent(const double value) noexcept
{
    // PSRLQ followed by CVTDQ2PD widens the stored exponent field. The
    // captured bias is subtracted later; subtracting 0x3ff here counts it twice.
    return static_cast<std::int32_t>((doubleBits(value) >> 52) & 0x7ffu);
}

double logarithmTimesExponentScalar(const double base, const double exponent,
                                    const unsigned lane) noexcept
{
    const std::uint64_t baseBits = doubleBits(base);
    const std::uint64_t normalizedBits =
        (baseBits & doubleBits(constantDouble(0x18086a140ULL, lane))) |
        doubleBits(constantDouble(0x18086a180ULL, lane));
    const double normalized = doubleFromBits(normalizedBits);
    const float normalizedFloat = static_cast<float>(normalized);
    const float reciprocalFloat =
        detail::ReciprocalEstimateNormalizedFloat32(normalizedFloat);
    const double reciprocalEstimate = static_cast<double>(reciprocalFloat);
    const double rounding = doubleFromWords(
        kReciprocalRoundingWords.data() + lane * 2u);
    const double reciprocal = detail::SubtractFloat64(
        detail::AddFloat64(reciprocalEstimate, rounding), rounding);
    const double delta = detail::SubtractFloat64(
        detail::MultiplyFloat64(normalized, reciprocal),
        constantDouble(0x18086a280ULL, lane));
    const bool aboveThreshold =
        constantDouble(0x18086a340ULL, lane) < reciprocal;
    const std::uint64_t biasBits =
        (aboveThreshold ? doubleBits(constantDouble(0x18086a380ULL, lane)) : 0ULL) |
        doubleBits(constantDouble(0x18086a3c0ULL, lane));
    const double bias = doubleFromBits(biasBits);
    const double exponentContribution = detail::MultiplyFloat64(
        detail::SubtractFloat64(static_cast<double>(originalDoubleExponent(base)), bias),
        constantDouble(0x18086a400ULL, lane));
    const double deltaSquared = detail::MultiplyFloat64(delta, delta);
    const double coefficient = detail::AddFloat64(
        detail::MultiplyFloat64(constantDouble(0x18086a100ULL, lane), delta),
        constantDouble(0x18086a120ULL, lane));
    double logarithm = detail::AddFloat64(
        delta, detail::MultiplyFloat64(coefficient, deltaSquared));
    logarithm = detail::AddFloat64(logarithm, reductionScalar(reciprocal));
    logarithm = detail::AddFloat64(logarithm, exponentContribution);
    return detail::MultiplyFloat64(logarithm, exponent);
}

double exponentialTableScalar(const std::size_t index) noexcept
{
    constexpr std::size_t tableStart =
        static_cast<std::size_t>((0x18086a500ULL - kConstantsAddress) / 4);
    return doubleFromWords(kConstants.words.data() + tableStart + index * 2);
}

double powerResultScalar(const double logarithmPower,
                         const unsigned lane) noexcept
{
    const double scaled = detail::MultiplyFloat64(
        constantDouble(0x18086e540ULL, lane), logarithmPower);
    const double rounding = constantDouble(0x18086e580ULL, lane);
    const double rounded = detail::AddFloat64(
        detail::SubtractFloat64(scaled,
                                constantDouble(0x18086e5c0ULL, lane)),
        rounding);
    const double residual = detail::SubtractFloat64(
        scaled, detail::SubtractFloat64(rounded, rounding));
    const double scaledResidual = detail::MultiplyFloat64(
        residual, constantDouble(0x18086e600ULL, lane));
    const std::uint64_t roundedBits = doubleBits(rounded);
    const std::uint32_t indexMask = constantWord(0x18086e640ULL, lane * 2u);
    const std::uint64_t masked = roundedBits & indexMask;
    const std::size_t index = lane == 0
        ? static_cast<std::uint32_t>(masked)
        : static_cast<std::uint16_t>(masked);
    const double table = exponentialTableScalar(index);
    const double approximation = detail::AddFloat64(
        detail::MultiplyFloat64(scaledResidual, table), table);
    const std::uint64_t exponentBits = (roundedBits >> 11) << 52;
    return doubleFromBits(doubleBits(approximation) + exponentBits);
}

bool exceptionalLane(const unsigned lane, const float base, const float exponent,
                     const double logarithmPower) noexcept
{
    const std::int32_t adjustedBase = signedWord(
        floatBits(base) - kExceptionWords[lane]);
    const std::int32_t baseLimit = signedWord(kExceptionWords[0x40 / 4 + lane]);
    const bool baseException = adjustedBase >= baseLimit;
    const std::int32_t exponentMagnitude = signedWord(
        floatBits(exponent) & kExceptionWords[0xc0 / 4 + lane]);
    const std::int32_t exponentLimit = signedWord(kExceptionWords[0x80 / 4 + lane]);
    const bool exponentException = exponentMagnitude >= exponentLimit;
    const std::uint32_t highPower = static_cast<std::uint32_t>(
        doubleBits(logarithmPower) >> 32);
    const std::int32_t maskedPower = signedWord(
        highPower & constantWord(0x18086e680ULL, lane));
    const std::int32_t powerLimit = signedWord(
        constantWord(0x18086e6c0ULL, lane));
    return baseException || exponentException || maskedPower > powerLimit;
}

struct NativeExponentStorage {
    std::array<float, 4> values{};

    NativeExponentStorage() noexcept
    {
        std::memcpy(values.data(), kExponentWords.data(), sizeof(values));
    }
};

}  // namespace

const float* NativePamPackedPowerExponent() noexcept
{
    static const NativeExponentStorage storage;
    return storage.values.data();
}

#if 0  // Retained SSE2 four-float packed entry point.
void EvaluatePamPackedPowerSelectorZero(const float* base,
                                       const float* exponent,
                                       float* output) noexcept
{
    const __m128 bases = _mm_loadu_ps(base);
    const __m128 exponents = _mm_loadu_ps(exponent);
    const __m128d lowerPower = logarithmTimesExponent(
        _mm_cvtps_pd(bases), _mm_cvtps_pd(exponents));
    const __m128d upperPower = logarithmTimesExponent(
        _mm_cvtps_pd(_mm_movehl_ps(bases, bases)),
        _mm_cvtps_pd(_mm_movehl_ps(exponents, exponents)));
    const unsigned exceptions = exceptionalLanes(bases, exponents, lowerPower, upperPower);
    const __m128 lowerResult = _mm_cvtpd_ps(powerResultPair(lowerPower));
    const __m128 upperResult = _mm_cvtpd_ps(powerResultPair(upperPower));
    const __m128 result = _mm_movelh_ps(lowerResult, upperResult);
    std::array<float, 4> values{};
    _mm_storeu_ps(values.data(), result);
    if (exceptions != 0) {
        std::array<float, 4> inputs{};
        _mm_storeu_ps(inputs.data(), bases);
        const __m128 factor = _mm_castsi128_ps(_mm_cvtsi32_si128(
            static_cast<int>(kZeroMultiplierWord)));
        for (unsigned lane = 0; lane < 4; ++lane) {
            if ((exceptions & (1U << lane)) != 0) {
                // Only +zero reaches this repair in the documented constructor
                // domain. Native 0x1805FC000 C47..50 and C84..93 double that
                // zero, then multiply the original factor by both zero terms.
                const __m128 value = _mm_set_ss(inputs[lane]);
                const __m128 doubled = _mm_add_ss(value, value);
                values[lane] = _mm_cvtss_f32(_mm_mul_ss(
                    _mm_mul_ss(factor, doubled), doubled));
            }
        }
    }
    std::memcpy(output, values.data(), sizeof(values));
}
#endif

void EvaluatePamPackedPowerSelectorZero(const float* base,
                                       const float* exponent,
                                       float* output) noexcept
{
    std::array<float, 4> inputs{};
    std::array<float, 4> exponents{};
    std::memcpy(inputs.data(), base, sizeof(inputs));
    std::memcpy(exponents.data(), exponent, sizeof(exponents));

    std::array<double, 4> logarithmPowers{};
    std::array<float, 4> values{};
    bool exceptions[4]{};
    for (unsigned lane = 0; lane < 4; ++lane) {
        logarithmPowers[lane] = logarithmTimesExponentScalar(
            static_cast<double>(inputs[lane]),
            static_cast<double>(exponents[lane]), lane & 1u);
        values[lane] = static_cast<float>(powerResultScalar(
            logarithmPowers[lane], lane & 1u));
        exceptions[lane] = exceptionalLane(
            lane, inputs[lane], exponents[lane], logarithmPowers[lane]);
    }

    const float factor = floatFromBits(kZeroMultiplierWord);
    for (unsigned lane = 0; lane < 4; ++lane) {
        if (exceptions[lane]) {
            // Native 0x1805FC000 doubles the input, then multiplies by it twice.
            const float doubled = detail::AddFloat32(inputs[lane], inputs[lane]);
            values[lane] = detail::MultiplyFloat32(
                detail::MultiplyFloat32(factor, doubled), doubled);
        }
    }
    std::memcpy(output, values.data(), sizeof(values));
}

}  // namespace catb::aac::recovered
