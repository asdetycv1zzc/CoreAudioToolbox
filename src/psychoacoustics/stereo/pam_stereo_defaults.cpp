#include "pam_stereo_defaults.h"
#include "detail/portable_numeric.h"

#include <cstdint>
#include <cstring>
// #include <emmintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {
namespace {

constexpr std::uint32_t kF9B8TableWords[19]{
    0x00000000u, 0x3e051eb8u, 0x3ecccccd, 0x3f266666u, 0x3f800000u,
    0x00000000u, 0x00000000u, 0x3d8f5c29u, 0x3e800000u, 0x3ed80347u,
    0x3f800000u, 0x00000000u, 0x43960000u, 0x44c80000u, 0x468ca000u,
    0x00000000u, 0x00000000u, 0x00000000u, 0x00000000u,
};

constexpr PamStereoSelectionStaticData kNativeStaticData{
    kF9B8TableWords,
    {
        0x219392efu, 0x43960000u, 0x41100000u, 0x40800000u, 0x3f800000u,
        0x80000000u, 0x3f666666u, 0x3f19999au, 0x3ecccccd, 0x3e4cccceu,
        0x3e999998u, 0x3faa3d71u, 0x3f7b0d65u, 0x3edb62f1u, 0x3ea8f5c3u,
        0x3f866666u, 0xbf800000u, 0xbe19999au, 0x41200000u, 0x3f000000u,
        // PairedNoiseFloor (63FAF4) precedes PairedVarianceScale (63AF64).
        0x44c80000u, 0x44a28000u, 0x43960000u, 0xbecccccdu,
        // 40B270 loads 6374C8, 6374C4 and 63B620 separately here.
        0x3f666666u, 0x3f400000u, 0x80000000u,
    },
    {0xffffffffu, 0x7fffffffu, 0xffffffffu, 0x7fffffffu},
    {0x3f000000u, 0x3f000000u, 0x3f000000u, 0x3f000000u},
    {0x3f800000u, 0x3f800000u, 0x3f800000u, 0x3f800000u},
    {0x40000000u, 0x40000000u, 0x40000000u, 0x40000000u},
    {0xbe19999au, 0xbe19999au, 0xbe19999au, 0xbe19999au},
    {0x41200000u, 0x41200000u, 0x41200000u, 0x41200000u},
    {0x1e3ce508u, 0x1e3ce508u, 0x1e3ce508u, 0x1e3ce508u},
};

constexpr std::uint32_t kLogPolynomial0[4]{
    0x3e9a209bu, 0x3e9a209bu, 0x3e9a209bu, 0x3e9a209bu,
};
constexpr std::uint32_t kLogPolynomial1[4]{
    0x3e943d93u, 0x3e943d93u, 0x3e943d93u, 0x3e943d93u,
};
constexpr std::uint32_t kLogPolynomial2[4]{
    0x3e319274u, 0x3e319274u, 0x3e319274u, 0x3e319274u,
};
constexpr std::uint32_t kLogPolynomial3[4]{
    0x3e096bb1u, 0x3e096bb1u, 0x3e096bb1u, 0x3e096bb1u,
};
constexpr std::uint32_t kLogMantissaMask[4]{
    0x007fffffu, 0x007fffffu, 0x007fffffu, 0x007fffffu,
};
constexpr std::uint32_t kLogFractionScale[4]{
    0x3ede5bd9u, 0x3ede5bd9u, 0x3ede5bd9u, 0x3ede5bd9u,
};
constexpr std::uint32_t kLogExponentBias[4]{127u, 127u, 127u, 127u};
constexpr std::uint32_t kLogOne[4]{
    0x3f800000u, 0x3f800000u, 0x3f800000u, 0x3f800000u,
};
constexpr std::uint32_t kLogExponentMask[4]{
    0x00800000u, 0x00800000u, 0x00800000u, 0x00800000u,
};
constexpr std::uint32_t kLogMantissaBias[4]{
    0x004afb10u, 0x004afb10u, 0x004afb10u, 0x004afb10u,
};
constexpr std::uint32_t kLogInfinity[4]{
    0x7f800000u, 0x7f800000u, 0x7f800000u, 0x7f800000u,
};
constexpr std::uint32_t kLogZero[4]{0u, 0u, 0u, 0u};
constexpr std::uint32_t kLogSignMask[4]{
    0xff800000u, 0xff800000u, 0xff800000u, 0xff800000u,
};
constexpr std::uint32_t kLogSubnormalCorrection[4]{
    0xc217b818u, 0xc217b818u, 0xc217b818u, 0xc217b818u,
};
constexpr std::uint32_t kLogMaxSubnormal[4]{
    0x007fffffu, 0x007fffffu, 0x007fffffu, 0x007fffffu,
};
constexpr std::uint32_t kLogSubnormalAddend[4]{
    0x807fffffu, 0x807fffffu, 0x807fffffu, 0x807fffffu,
};
constexpr std::uint32_t kLogAbsoluteMask[4]{
    0x7fffffffu, 0x7fffffffu, 0x7fffffffu, 0x7fffffffu,
};

// The 64 captured QWORD entries at 0x180862700; their high DWORDs are zero.
constexpr std::uint64_t kExpTableWords[64]{
    0x0000000000000000ULL, 0x00000000000164d2ULL, 0x000000000002cd87ULL, 0x0000000000043a29ULL,
    0x000000000005aac3ULL, 0x0000000000071f62ULL, 0x000000000008980fULL, 0x00000000000a14d5ULL,
    0x00000000000b95c2ULL, 0x00000000000d1adfULL, 0x00000000000ea43aULL, 0x00000000001031dcULL,
    0x000000000011c3d3ULL, 0x0000000000135a2bULL, 0x000000000014f4f0ULL, 0x000000000016942dULL,
    0x00000000001837f0ULL, 0x000000000019e046ULL, 0x00000000001b8d3aULL, 0x00000000001d3edaULL,
    0x00000000001ef532ULL, 0x000000000020b051ULL, 0x0000000000227043ULL, 0x0000000000243516ULL,
    0x000000000025fed7ULL, 0x000000000027cd94ULL, 0x000000000029a15bULL, 0x00000000002b7a3aULL,
    0x00000000002d583fULL, 0x00000000002f3b79ULL, 0x00000000003123f6ULL, 0x00000000003311c4ULL,
    0x00000000003504f3ULL, 0x000000000036fd92ULL, 0x000000000038fbafULL, 0x00000000003aff5bULL,
    0x00000000003d08a4ULL, 0x00000000003f179aULL, 0x0000000000412c4dULL, 0x00000000004346cdULL,
    0x000000000045672aULL, 0x0000000000478d75ULL, 0x000000000049b9beULL, 0x00000000004bec15ULL,
    0x00000000004e248cULL, 0x0000000000506334ULL, 0x000000000052a81eULL, 0x000000000054f35bULL,
    0x00000000005744fdULL, 0x0000000000599d16ULL, 0x00000000005bfbb8ULL, 0x00000000005e60f5ULL,
    0x000000000060ccdfULL, 0x0000000000633f89ULL, 0x000000000065b907ULL, 0x000000000068396aULL,
    0x00000000006ac0c7ULL, 0x00000000006d4f30ULL, 0x00000000006fe4baULL, 0x0000000000728177ULL,
    0x000000000075257dULL, 0x000000000077d0dfULL, 0x00000000007a83b3ULL, 0x00000000007d3e0cULL,
};

// Captured DWORDs indexed by the low-pair sign mask in 0x1805f87e0.
constexpr std::uint32_t kExpScaleWords900[16]{
    0x58800000u, 0x00000000u, 0x58800000u, 0x00000000u,
    0x26800000u, 0x00000000u, 0x58800000u, 0x00000000u,
    0x58800000u, 0x00000000u, 0x26800000u, 0x00000000u,
    0x26800000u, 0x00000000u, 0x26800000u, 0x00000000u,
};
constexpr std::uint32_t kExpExponentCorrections940[16]{
    0xffffffceu, 0x00000000u, 0xffffffceu, 0x00000000u,
    0x00000032u, 0x00000000u, 0xffffffceu, 0x00000000u,
    0xffffffceu, 0x00000000u, 0x00000032u, 0x00000000u,
    0x00000032u, 0x00000000u, 0x00000032u, 0x00000000u,
};
constexpr std::uint32_t kExpMagnitudeScales980[16]{
    0x7f000000u, 0x00000000u, 0x7f000000u, 0x00000000u,
    0x00800000u, 0x00000000u, 0x7f000000u, 0x00000000u,
    0x7f000000u, 0x00000000u, 0x00800000u, 0x00000000u,
    0x00800000u, 0x00000000u, 0x00800000u, 0x00000000u,
};
constexpr std::uint32_t kExpInfinityScales9c0[16]{
    0x7f800000u, 0x00000000u, 0x7f800000u, 0x00000000u,
    0x00000000u, 0x00000000u, 0x7f800000u, 0x00000000u,
    0x7f800000u, 0x00000000u, 0x00000000u, 0x00000000u,
    0x00000000u, 0x00000000u, 0x00000000u, 0x00000000u,
};

constexpr std::uint32_t kExpOne = 0x3f800000u;
constexpr std::uint32_t kExpInfinity = 0x7f800000u;
constexpr std::uint32_t kExpAbsoluteMask = 0x7fffffffu;
constexpr std::uint32_t kExpModerateLimit = 0x42d20000u;
constexpr std::uint32_t kExpFastLimit = 0x42ad0000u;
constexpr std::uint32_t kExpScale = 0x42b8aa3bu;
constexpr std::uint32_t kExpMagic = 0xcb400000u;
constexpr std::uint32_t kExpHighReduction = 0x3c316000u;
constexpr std::uint32_t kExpLowReduction = 0x3690bfbfu;
constexpr std::uint32_t kExpExponentBias = 0x00001f80u;
constexpr std::uint32_t kExpPolynomialConstant = 0x40000000u;

static_assert(sizeof(kExpTableWords) / sizeof(kExpTableWords[0]) == 64);

float floatFromBits(const std::uint32_t bits) noexcept
{
    float value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

std::uint32_t floatBits(const float value) noexcept
{
    std::uint32_t bits;
    std::memcpy(&bits, &value, sizeof(bits));
    return bits;
}

std::int32_t signedWord(const std::uint32_t bits) noexcept
{
    std::int32_t value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

std::uint32_t booleanMask(const bool condition) noexcept
{
    return condition ? 0xffffffffu : 0u;
}

#if 0  // Retained original SSE scalar arithmetic wrappers.
float addFloat(const float left, const float right) noexcept
{ return _mm_cvtss_f32(_mm_add_ss(_mm_set_ss(left), _mm_set_ss(right))); }
float subtractFloat(const float left, const float right) noexcept
{ return _mm_cvtss_f32(_mm_sub_ss(_mm_set_ss(left), _mm_set_ss(right))); }
float multiplyFloat(const float left, const float right) noexcept
{ return _mm_cvtss_f32(_mm_mul_ss(_mm_set_ss(left), _mm_set_ss(right))); }
float divideFloat(const float left, const float right) noexcept
{ return _mm_cvtss_f32(_mm_div_ss(_mm_set_ss(left), _mm_set_ss(right))); }
#endif

float addFloat(const float left, const float right) noexcept
{
    return detail::AddFloat32(left, right);
}

float subtractFloat(const float left, const float right) noexcept
{
    return detail::SubtractFloat32(left, right);
}

float multiplyFloat(const float left, const float right) noexcept
{
    return detail::MultiplyFloat32(left, right);
}

float divideFloat(const float numerator, const float denominator) noexcept
{
    return detail::DivideFloat32(numerator, denominator);
}

float nativeLogLane(const float input, const std::size_t lane) noexcept
{
    const std::uint32_t bits = floatBits(input);
    const std::uint32_t absoluteBits = bits & kLogAbsoluteMask[lane];
    const std::uint32_t infinity = kLogInfinity[lane];
    const std::uint32_t uVar36 =
        (booleanMask(bits == infinity) & infinity) |
        (booleanMask(absoluteBits == kLogZero[lane]) & kLogSignMask[lane]) |
        (booleanMask(signedWord(infinity) < signedWord(absoluteBits)) & bits) |
        booleanMask(signedWord(kLogMaxSubnormal[lane]) <
                    signedWord(bits + kLogSubnormalAddend[lane]));
    const std::uint32_t uVar4 = booleanMask(
        signedWord(infinity) < signedWord(bits + infinity));
    const std::uint32_t uVar37Initial = booleanMask(uVar36 == kLogZero[lane]);
    const std::uint32_t normalizedBits = floatBits(subtractFloat(
        floatFromBits(bits | kLogOne[lane]), floatFromBits(kLogOne[lane])));
    const std::uint32_t uVar37 =
        (uVar4 & normalizedBits) |
        (~uVar4 & ((~uVar37Initial & kLogOne[lane]) |
                   (bits & uVar37Initial)));
    const std::uint32_t uVar19 = kLogMantissaMask[lane] & uVar37;
    const std::uint32_t uVar12 =
        (kLogMantissaBias[lane] + uVar19) & kLogExponentMask[lane];
    const float fraction = floatFromBits(
        uVar19 | (kLogOne[lane] ^ uVar12));
    const float delta = subtractFloat(fraction, floatFromBits(kLogOne[lane]));
    const float ratio = divideFloat(
        delta, addFloat(fraction, floatFromBits(kLogOne[lane])));
    const float ratioSquared = multiplyFloat(ratio, ratio);
    const float scaledDelta = multiplyFloat(
        floatFromBits(kLogFractionScale[lane]), delta);

    float polynomial = multiplyFloat(
        multiplyFloat(floatFromBits(kLogPolynomial3[lane]), ratioSquared),
        ratioSquared);
    polynomial = addFloat(polynomial, floatFromBits(kLogPolynomial1[lane]));
    polynomial = multiplyFloat(polynomial, ratioSquared);
    polynomial = addFloat(
        polynomial,
        multiplyFloat(multiplyFloat(ratioSquared, ratioSquared),
                      floatFromBits(kLogPolynomial2[lane])));
    polynomial = subtractFloat(polynomial, scaledDelta);
    polynomial = addFloat(multiplyFloat(polynomial, ratio), scaledDelta);

    std::int32_t exponent = (signedWord(uVar37) >> 23) -
                            signedWord(kLogExponentBias[lane]);
    exponent += signedWord(uVar12) >> 23;
    const float exponentTerm = multiplyFloat(
        static_cast<float>(exponent), floatFromBits(kLogPolynomial0[lane]));
    const float result = addFloat(exponentTerm, polynomial);
    const std::uint32_t subnormalCorrection =
        uVar4 & kLogSubnormalCorrection[lane];
    return addFloat(floatFromBits(floatBits(result) | uVar36),
                    floatFromBits(subnormalCorrection));
}

struct NativeExpLaneTerms {
    std::uint32_t magicBits;
    float polynomial;
};

NativeExpLaneTerms nativeExpLaneTerms(const float input) noexcept
{
    const float scaled = multiplyFloat(floatFromBits(kExpScale), input);
    const float magic = subtractFloat(scaled, floatFromBits(kExpMagic));
    const float roundedScale = addFloat(floatFromBits(kExpMagic), magic);
    float residual = subtractFloat(
        input, multiplyFloat(floatFromBits(kExpHighReduction), roundedScale));
    residual = subtractFloat(
        residual, multiplyFloat(roundedScale, floatFromBits(kExpLowReduction)));
    float polynomial = addFloat(
        addFloat(addFloat(residual, residual),
                 floatFromBits(kExpPolynomialConstant)),
        multiplyFloat(residual, residual));
    return {floatBits(magic), polynomial};
}

float nativeExpFast(const NativeExpLaneTerms& terms) noexcept
{
    const std::uint32_t tableIndex = terms.magicBits & 0x3fu;
    const std::uint32_t exponentBits =
        (((kExpExponentBias + terms.magicBits) >> 6) << 23);
    const std::uint32_t tableBits =
        static_cast<std::uint32_t>(kExpTableWords[tableIndex]);
    return multiplyFloat(terms.polynomial, floatFromBits(exponentBits | tableBits));
}

bool isNanWord(const std::uint32_t bits) noexcept
{
    return (bits & 0x7f800000u) == 0x7f800000u &&
           (bits & 0x007fffffu) != 0;
}

float nativeExpSlow(const float input, const std::size_t lane,
                    const std::uint32_t signSelector,
                    const NativeExpLaneTerms& terms) noexcept
{
    const std::uint32_t inputBits = floatBits(input);
    const std::uint32_t absoluteBits = inputBits & kExpAbsoluteMask;
    const std::uint32_t fastMask = booleanMask(absoluteBits < kExpFastLimit);
    const std::uint32_t moderateMask = booleanMask(
        absoluteBits >= kExpFastLimit && absoluteBits < kExpModerateLimit);
    const std::uint32_t tableIndex = terms.magicBits & 0x3fu;
    const std::size_t signIndex = static_cast<std::size_t>(signSelector) * 4u + lane * 2u;
    const std::uint32_t activeMagic = terms.magicBits & moderateMask;
    const std::uint32_t exponentIndex =
        ((activeMagic + kExpExponentBias) >> 6) +
        static_cast<std::uint32_t>(signedWord(
            kExpExponentCorrections940[signIndex]));
    const std::uint32_t exponentBits = exponentIndex * 0x00800000u;
    const std::uint32_t tableBits =
        static_cast<std::uint32_t>(kExpTableWords[tableIndex]) & moderateMask;
    const float scale = floatFromBits(exponentBits | tableBits);
    const float activePolynomial = floatFromBits(
        floatBits(terms.polynomial) & moderateMask);
    const float correctionScale = floatFromBits(kExpScaleWords900[signIndex]);
    const float moderateResult = multiplyFloat(
        multiplyFloat(activePolynomial, scale), correctionScale);

    const float fastResult = nativeExpFast(terms);
    const std::uint32_t fastResultBits = floatBits(fastResult) & fastMask;
    const std::uint32_t belowModerateMask =
        booleanMask(absoluteBits < kExpModerateLimit);
    const std::uint32_t belowInfinityMask =
        booleanMask(absoluteBits < kExpInfinity);
    const std::uint32_t infinityMask =
        booleanMask(absoluteBits == kExpInfinity);
    const std::uint32_t nanMask = booleanMask(isNanWord(kExpOne) ||
                                              isNanWord(inputBits));
    const std::uint32_t specialBits =
        (kExpMagnitudeScales980[signIndex] & ~belowModerateMask &
         belowInfinityMask) |
        (kExpInfinityScales9c0[signIndex] & infinityMask) |
        (inputBits & nanMask);
    const float specialValue = floatFromBits(specialBits);
    const float extremeResult = multiplyFloat(specialValue, specialValue);
    const std::uint32_t resultBits = floatBits(moderateResult) |
                                     fastResultBits |
                                     floatBits(extremeResult);
    return floatFromBits(resultBits);
}

void nativeLogPair(void*, const float input[2], float output[2]) noexcept
{
    const float first = input[0];
    const float second = input[1];
    output[0] = nativeLogLane(first, 0);
    output[1] = nativeLogLane(second, 1);
}

void nativeExpPair(void*, const float input[2], float output[2]) noexcept
{
    const float first = input[0];
    const float second = input[1];
    const NativeExpLaneTerms firstTerms = nativeExpLaneTerms(first);
    const NativeExpLaneTerms secondTerms = nativeExpLaneTerms(second);
    const std::uint32_t firstBits = floatBits(first);
    const std::uint32_t secondBits = floatBits(second);
    const std::uint32_t signSelector =
        ((firstBits >> 31) & 1u) | (((secondBits >> 31) & 1u) << 1);
    const bool useSlowPath =
        (firstBits & kExpAbsoluteMask) > kExpFastLimit ||
        (secondBits & kExpAbsoluteMask) > kExpFastLimit;
    if (useSlowPath) {
        output[0] = nativeExpSlow(first, 0, signSelector, firstTerms);
        output[1] = nativeExpSlow(second, 1, signSelector, secondTerms);
        return;
    }
    output[0] = nativeExpFast(firstTerms);
    output[1] = nativeExpFast(secondTerms);
}

}  // namespace

const PamStereoSelectionStaticData& NativePamStereoSelectionStaticData() noexcept
{
    return kNativeStaticData;
}

PamStereoSelectionBindings MakeNativePamStereoSelectionBindings(
    FrameAssemblyErrorFactory errorFactory,
    FrameAssemblyErrorReporter reportError, std::int32_t cpuSelector) noexcept
{
    return {
        &NativePamStereoSelectionStaticData(),
        &GetNativePsychoacousticModelStaticData(),
        {nullptr, nullptr, nullptr, nullptr, &nativeLogPair, &nativeExpPair},
        errorFactory,
        reportError,
        cpuSelector,
    };
}

}  // namespace catb::aac::recovered
