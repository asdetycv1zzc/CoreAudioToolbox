#include "scalar_logarithm.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include "detail/portable_numeric.h"
// #include <xmmintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(float) == 4);
static_assert(sizeof(std::uint32_t) == 4);
static_assert(sizeof(void*) == 8);

// Original DWORDs at 0x180728E00, 0x180729010, and 0x180729220.
// Each table has 129 entries; the captured gaps between tables are excluded.
constexpr std::uint32_t kReductionTable[] = {
    0x40000000u, 0x3FFE03F8u, 0x3FFC0FC1u, 0x3FFA232Du,
    0x3FF83E10u, 0x3FF6603Eu, 0x3FF4898Du, 0x3FF2B9D6u,
    0x3FF0F0F1u, 0x3FEF2EB7u, 0x3FED7304u, 0x3FEBBDB3u,
    0x3FEA0EA1u, 0x3FE865ACu, 0x3FE6C2B4u, 0x3FE52598u,
    0x3FE38E39u, 0x3FE1FC78u, 0x3FE07038u, 0x3FDEE95Cu,
    0x3FDD67C9u, 0x3FDBEB62u, 0x3FDA740Eu, 0x3FD901B2u,
    0x3FD79436u, 0x3FD62B81u, 0x3FD4C77Bu, 0x3FD3680Du,
    0x3FD20D21u, 0x3FD0B6A0u, 0x3FCF6475u, 0x3FCE168Au,
    0x3FCCCCCDu, 0x3FCB8728u, 0x3FCA4588u, 0x3FC907DAu,
    0x3FC7CE0Cu, 0x3FC6980Cu, 0x3FC565C8u, 0x3FC43730u,
    0x3FC30C31u, 0x3FC1E4BCu, 0x3FC0C0C1u, 0x3FBFA030u,
    0x3FBE82FAu, 0x3FBD6910u, 0x3FBC5264u, 0x3FBB3EE7u,
    0x3FBA2E8Cu, 0x3FB92144u, 0x3FB81703u, 0x3FB70FBBu,
    0x3FB60B61u, 0x3FB509E7u, 0x3FB40B41u, 0x3FB30F63u,
    0x3FB21643u, 0x3FB11FD4u, 0x3FB02C0Bu, 0x3FAF3ADEu,
    0x3FAE4C41u, 0x3FAD602Bu, 0x3FAC7692u, 0x3FAB8F6Au,
    0x3FAAAAABu, 0x3FA9C84Au, 0x3FA8E83Fu, 0x3FA80A81u,
    0x3FA72F05u, 0x3FA655C4u, 0x3FA57EB5u, 0x3FA4A9CFu,
    0x3FA3D70Au, 0x3FA3065Eu, 0x3FA237C3u, 0x3FA16B31u,
    0x3FA0A0A1u, 0x3F9FD80Au, 0x3F9F1166u, 0x3F9E4CADu,
    0x3F9D89D9u, 0x3F9CC8E1u, 0x3F9C09C1u, 0x3F9B4C70u,
    0x3F9A90E8u, 0x3F99D723u, 0x3F991F1Au, 0x3F9868C8u,
    0x3F97B426u, 0x3F97012Eu, 0x3F964FDAu, 0x3F95A025u,
    0x3F94F209u, 0x3F944581u, 0x3F939A86u, 0x3F92F114u,
    0x3F924925u, 0x3F91A2B4u, 0x3F90FDBCu, 0x3F905A38u,
    0x3F8FB824u, 0x3F8F177Au, 0x3F8E7835u, 0x3F8DDA52u,
    0x3F8D3DCBu, 0x3F8CA29Cu, 0x3F8C08C1u, 0x3F8B7034u,
    0x3F8AD8F3u, 0x3F8A42F8u, 0x3F89AE41u, 0x3F891AC7u,
    0x3F888889u, 0x3F87F781u, 0x3F8767ABu, 0x3F86D905u,
    0x3F864B8Au, 0x3F85BF37u, 0x3F853408u, 0x3F84A9FAu,
    0x3F842108u, 0x3F839930u, 0x3F83126Fu, 0x3F828CC0u,
    0x3F820821u, 0x3F81848Eu, 0x3F810204u, 0x3F808081u,
    0x3F800000u
};

constexpr std::uint32_t kMainTable[] = {
    0x00000000u, 0x3BFF0000u, 0x3C7E0000u, 0x3CBDC000u,
    0x3CFC1000u, 0x3D1CF000u, 0x3D3BA000u, 0x3D5A1000u, 0x3D785000u,
    0x3D8B2000u, 0x3D9A0000u, 0x3DA8D000u, 0x3DB78000u,
    0x3DC61000u, 0x3DD49000u, 0x3DE2F000u, 0x3DF13000u,
    0x3DFF6000u, 0x3E06B000u, 0x3E0DB000u, 0x3E14A000u,
    0x3E1B8000u, 0x3E226000u, 0x3E293000u, 0x3E2FF000u,
    0x3E36B000u, 0x3E3D5000u, 0x3E43F000u, 0x3E4A9000u,
    0x3E511000u, 0x3E579000u, 0x3E5E1000u, 0x3E647000u,
    0x3E6AE000u, 0x3E713000u, 0x3E778000u, 0x3E7DC000u,
    0x3E820000u, 0x3E851000u, 0x3E882000u, 0x3E8B3000u,
    0x3E8E4000u, 0x3E914000u, 0x3E944000u, 0x3E974000u,
    0x3E9A3000u, 0x3E9D3000u, 0x3EA02000u, 0x3EA30000u,
    0x3EA5F000u, 0x3EA8D000u, 0x3EABB000u, 0x3EAE8000u,
    0x3EB16000u, 0x3EB43000u, 0x3EB70000u, 0x3EB9C000u,
    0x3EBC9000u, 0x3EBF5000u, 0x3EC21000u, 0x3EC4D000u,
    0x3EC78000u, 0x3ECA3000u, 0x3ECCE000u, 0x3ECF9000u,
    0x3ED24000u, 0x3ED4E000u, 0x3ED78000u, 0x3EDA2000u,
    0x3EDCC000u, 0x3EDF5000u, 0x3EE1E000u, 0x3EE47000u,
    0x3EE70000u, 0x3EE99000u, 0x3EEC1000u, 0x3EEEA000u,
    0x3EF12000u, 0x3EF3A000u, 0x3EF61000u, 0x3EF89000u,
    0x3EFB0000u, 0x3EFD7000u, 0x3EFFE000u, 0x3F012000u,
    0x3F025000u, 0x3F039000u, 0x3F04C000u, 0x3F05F000u,
    0x3F072000u, 0x3F084000u, 0x3F097000u, 0x3F0AA000u,
    0x3F0BC000u, 0x3F0CF000u, 0x3F0E1000u, 0x3F0F4000u,
    0x3F106000u, 0x3F118000u, 0x3F12A000u, 0x3F13C000u,
    0x3F14E000u, 0x3F160000u, 0x3F172000u, 0x3F183000u,
    0x3F195000u, 0x3F1A7000u, 0x3F1B8000u, 0x3F1C9000u,
    0x3F1DB000u, 0x3F1EC000u, 0x3F1FD000u, 0x3F20E000u,
    0x3F21F000u, 0x3F230000u, 0x3F241000u, 0x3F252000u,
    0x3F263000u, 0x3F273000u, 0x3F284000u, 0x3F295000u,
    0x3F2A5000u, 0x3F2B5000u, 0x3F2C6000u, 0x3F2D6000u,
    0x3F2E6000u, 0x3F2F7000u, 0x3F307000u, 0x3F317000u
};

constexpr std::uint32_t kCorrectionTable[] = {
    0x00000000u, 0x3429AC41u, 0x35A8B0FCu, 0x368D83EAu,
    0x361B0E78u, 0x3687B9FEu, 0x3631EC65u, 0x36DD7119u,
    0x35C30045u, 0x379B7751u, 0x37EBCB0Du, 0x37839F83u,
    0x37528AE5u, 0x37A2EB18u, 0x36DA7495u, 0x36A91EB7u,
    0x3783B715u, 0x371131DBu, 0x383F3E68u, 0x38156A97u,
    0x38297C0Fu, 0x387E100Fu, 0x3815B665u, 0x37E5E3A1u,
    0x38183853u, 0x35FE719Du, 0x38448108u, 0x38503290u,
    0x373539E8u, 0x385E0FF1u, 0x3864A740u, 0x3786742Du,
    0x387BE3CDu, 0x3685AD3Eu, 0x3803B715u, 0x37ADCBDCu,
    0x380C36AFu, 0x371652D3u, 0x38927139u, 0x38C5FCD7u,
    0x38AE55D5u, 0x3818C169u, 0x38A0FDE7u, 0x38AD09EFu,
    0x3862BAE1u, 0x38EECD4Cu, 0x3798AAD2u, 0x37421A1Au,
    0x38C5E10Eu, 0x37BF2AEEu, 0x382D872Du, 0x37EE2E8Au,
    0x38DEDFACu, 0x3802F2B9u, 0x38481E9Bu, 0x380EAA2Bu,
    0x38EBFB5Du, 0x38255FDDu, 0x38783B82u, 0x3851DA1Eu,
    0x374E1B05u, 0x388F439Bu, 0x38CA0E10u, 0x38CAC08Bu,
    0x3891F65Fu, 0x378121CBu, 0x386C9A9Au, 0x38949923u,
    0x38777BCCu, 0x37B12D26u, 0x38A6CED3u, 0x38EBD3E6u,
    0x38FBE3CDu, 0x38D785C2u, 0x387E7E00u, 0x38F392C5u,
    0x37D40983u, 0x38081A7Cu, 0x3784C3ADu, 0x38CCE923u,
    0x380F5FAFu, 0x3891FD38u, 0x38AC47BCu, 0x3897042Bu,
    0x392952D2u, 0x396FCED4u, 0x37F97073u, 0x385E9EAEu,
    0x3865C84Au, 0x38130BA3u, 0x3979CF16u, 0x3938CAC9u,
    0x38C3D2F4u, 0x39755DECu, 0x38E6B467u, 0x395C0FB8u,
    0x383EBCE0u, 0x38DCD192u, 0x39186BDFu, 0x392DE74Cu,
    0x392F0944u, 0x391BFF61u, 0x38E9ED44u, 0x38686DC8u,
    0x396B99A7u, 0x39099C89u, 0x37A27673u, 0x390BDAA3u,
    0x397069ABu, 0x388449FFu, 0x39013538u, 0x392DC268u,
    0x3947F423u, 0x394FF17Cu, 0x3945E10Eu, 0x3929E8F5u,
    0x38F85DB0u, 0x38735F99u, 0x396C08DBu, 0x3909E600u,
    0x37B4996Fu, 0x391233CCu, 0x397CEAD9u, 0x38ADB5CDu,
    0x3920261Au, 0x3958EE36u, 0x35AA4905u, 0x37CBD11Eu,
    0x3805FDF4u
};

static_assert(sizeof(kReductionTable) / sizeof(kReductionTable[0]) == 129);
static_assert(sizeof(kMainTable) / sizeof(kMainTable[0]) == 129);
static_assert(sizeof(kCorrectionTable) / sizeof(kCorrectionTable[0]) == 129);
static_assert(kReductionTable[0] == 0x40000000u &&
              kReductionTable[128] == 0x3F800000u);
static_assert(kMainTable[0] == 0 &&
              kMainTable[128] == 0x3F317000u);
static_assert(kCorrectionTable[0] == 0 &&
              kCorrectionTable[128] == 0x3805FDF4u);

constexpr std::uint32_t kPositiveInfinity = 0x7F800000u;
constexpr std::uint32_t kNegativeInfinity = 0xFF800000u;
constexpr std::uint32_t kNegativeQuietNaN = 0xFFC00000u;
constexpr std::uint32_t kQuietNaNBit = 0x00400000u;
constexpr std::uint32_t kMantissaMask = 0x007FFFFFu;
constexpr std::uint32_t kAbsoluteMask = 0x7FFFFFFFu;
constexpr std::uint32_t kExponentBias = 127u;
constexpr std::uint32_t kSubnormalExponentBias = 253u;
constexpr std::uint32_t kReductionExponentMask = 0x007F0000u;
constexpr std::uint32_t kReductionHalfBit = 0x00008000u;
constexpr std::uint32_t kFloatOneBits = 0x3F800000u;
constexpr std::uint32_t kFloatTwoBits = 0x40000000u;
constexpr std::uint32_t kReductionCenterBits = 0x3F000000u;
constexpr std::uint32_t kNearOneLimitBits = 0x3D800000u;
constexpr std::uint32_t kNearPolynomialMultiplierBits = 0x3DAAAAABu;
constexpr std::uint32_t kNearPolynomialAddendBits = 0x3C4CCCCDu;
constexpr std::uint32_t kMainLogCoefficientBits = 0x3F317000u;
constexpr std::uint32_t kExponentCorrectionCoefficientBits = 0x3805FDF4u;
constexpr std::uint32_t kMainPolynomialMultiplierBits = 0x3EAAAAABu;
constexpr std::uint32_t kMainPolynomialAddendBits = 0x3F000000u;
constexpr std::uint32_t kLogErrorOperation = 0x1Au;
constexpr char kLogFunctionName[] = "logf";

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

#if 0  // Retained SSE helpers.
float addScalar(const float left, const float right) noexcept
{
    return _mm_cvtss_f32(
        _mm_add_ss(_mm_set_ss(left), _mm_set_ss(right)));
}

float subtractScalar(const float left, const float right) noexcept
{
    return _mm_cvtss_f32(
        _mm_sub_ss(_mm_set_ss(left), _mm_set_ss(right)));
}

float multiplyScalar(const float left, const float right) noexcept
{
    return _mm_cvtss_f32(
        _mm_mul_ss(_mm_set_ss(left), _mm_set_ss(right)));
}

float divideScalar(const float left, const float right) noexcept
{
    return _mm_cvtss_f32(
        _mm_div_ss(_mm_set_ss(left), _mm_set_ss(right)));
}

float integerToScalar(const std::int32_t value) noexcept
{
    return _mm_cvtss_f32(_mm_cvtepi32_ps(_mm_cvtsi32_si128(value)));
}

bool lessOrEqualScalar(const float left, const float right) noexcept
{
    return _mm_comile_ss(_mm_set_ss(left), _mm_set_ss(right)) != 0;
}

bool equalScalar(const float left, const float right) noexcept
{
    return _mm_comieq_ss(_mm_set_ss(left), _mm_set_ss(right)) != 0;
}

bool lessScalar(const float left, const float right) noexcept
{
    return _mm_comilt_ss(_mm_set_ss(left), _mm_set_ss(right)) != 0;
}

#endif

float addScalar(float left, float right) noexcept
{
    return detail::AddFloat32(left, right);
}
float subtractScalar(float left, float right) noexcept
{
    return detail::SubtractFloat32(left, right);
}
float multiplyScalar(float left, float right) noexcept
{
    return detail::MultiplyFloat32(left, right);
}
float divideScalar(float left, float right) noexcept
{
    return detail::DivideFloat32(left, right);
}
float integerToScalar(std::int32_t value) noexcept
{
    return static_cast<float>(value);
}
bool lessOrEqualScalar(float left, float right) noexcept
{
    return left <= right;
}
bool equalScalar(float left, float right) noexcept
{
    return left == right;
}
bool lessScalar(float left, float right) noexcept
{
    return left < right;
}

float tableFloat(const std::uint32_t* const table,
                 const std::uint32_t index) noexcept
{
    return floatFromBits(table[index]);
}

float forwardError(const float operand, const float result,
                   const std::uint32_t errorMode,
                   const ScalarLogErrorHandler handler)
{
    return handler(operand, result, errorMode, kLogErrorOperation,
                   kLogFunctionName);
}

}  // namespace

float ComputeScalarLogarithmSse(
    const float value, const ScalarLogErrorHandler errorHandler)
{
    const std::uint32_t inputBits = floatBits(value);
    const std::uint32_t absoluteBits = inputBits & kAbsoluteMask;
    if (absoluteBits >= kPositiveInfinity) {
        if (inputBits == kPositiveInfinity)
            return value;
        if (inputBits == kNegativeInfinity) {
            return forwardError(value, floatFromBits(kNegativeQuietNaN), 2,
                                errorHandler);
        }
        return floatFromBits(inputBits | kQuietNaNBit);
    }

    const std::int32_t exponentInteger =
        static_cast<std::int32_t>(inputBits >> 23) -
        static_cast<std::int32_t>(kExponentBias);
    float exponent = integerToScalar(exponentInteger);
    const std::uint32_t mantissaBits = inputBits & kMantissaMask;
    if (lessOrEqualScalar(value, 0.0f)) {
        if (equalScalar(value, 0.0f)) {
            return forwardError(value, floatFromBits(kNegativeInfinity), 1,
                                errorHandler);
        }
        return forwardError(value, floatFromBits(kNegativeQuietNaN), 2,
                            errorHandler);
    }

    std::uint32_t reductionSourceBits = inputBits;
    if (equalScalar(exponent, -127.0f)) {
        const float normalized = subtractScalar(
            floatFromBits(mantissaBits | kFloatOneBits),
            floatFromBits(kFloatOneBits));
        const std::uint32_t normalizedBits = floatBits(normalized);
        reductionSourceBits = normalizedBits & kMantissaMask;
        exponent = integerToScalar(
            static_cast<std::int32_t>(normalizedBits >> 23) -
            static_cast<std::int32_t>(kSubnormalExponentBias));
    }

    const std::uint32_t reducedBits =
        (reductionSourceBits & kReductionExponentMask) +
        ((reductionSourceBits & kReductionHalfBit) << 1);
    const std::uint32_t tableIndex = reducedBits >> 16;
    const float differenceForReduction =
        subtractScalar(value, floatFromBits(kFloatOneBits));
    const float maskedDifference =
        floatFromBits(floatBits(differenceForReduction) & kAbsoluteMask);

    if (lessScalar(maskedDifference, floatFromBits(kNearOneLimitBits))) {
        const float delta = subtractScalar(value, floatFromBits(kFloatOneBits));
        const float denominator = addScalar(floatFromBits(kFloatTwoBits), delta);
        const float ratio = divideScalar(delta, denominator);
        const float correction = multiplyScalar(delta, ratio);
        const float doubledRatio = addScalar(ratio, ratio);
        const float square = multiplyScalar(doubledRatio, doubledRatio);
        const float cube = multiplyScalar(doubledRatio, square);
        float polynomial = multiplyScalar(
            square, floatFromBits(kNearPolynomialMultiplierBits));
        polynomial = addScalar(
            polynomial, floatFromBits(kNearPolynomialAddendBits));
        polynomial = multiplyScalar(polynomial, cube);
        polynomial = subtractScalar(polynomial, correction);
        return addScalar(delta, polynomial);
    }

    const float reducedCenter = floatFromBits(reducedBits | kReductionCenterBits);
    const float mantissaCenter =
        floatFromBits((reductionSourceBits & kMantissaMask) | kReductionCenterBits);
    float reduced = subtractScalar(reducedCenter, mantissaCenter);
    reduced = multiplyScalar(reduced, tableFloat(kReductionTable, tableIndex));

    float polynomial = multiplyScalar(
        reduced, floatFromBits(kMainPolynomialMultiplierBits));
    const float square = multiplyScalar(reduced, reduced);
    polynomial = addScalar(polynomial,
                           floatFromBits(kMainPolynomialAddendBits));
    float exponentCorrection =
        floatFromBits(kExponentCorrectionCoefficientBits);
    polynomial = multiplyScalar(polynomial, square);
    exponentCorrection = multiplyScalar(exponentCorrection, exponent);
    reduced = addScalar(reduced, polynomial);
    exponentCorrection = subtractScalar(exponentCorrection, reduced);
    float result = multiplyScalar(floatFromBits(kMainLogCoefficientBits), exponent);
    exponentCorrection = addScalar(
        exponentCorrection, tableFloat(kCorrectionTable, tableIndex));
    result = addScalar(result, tableFloat(kMainTable, tableIndex));
    return addScalar(result, exponentCorrection);
}

}  // namespace catb::aac::recovered
