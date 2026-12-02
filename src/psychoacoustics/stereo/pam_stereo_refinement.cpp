#include "pam_stereo_refinement.h"

#include "psychoacoustic_model.h"
#include "pam_stereo_selection.h"
#include "detail/portable_numeric.h"

// #include <emmintrin.h>  // Retained CPU-specific dependencies.
// #include <xmmintrin.h>

#include <cstddef>
#include <cstdint>
#include <cstring>

namespace catb::aac::recovered {
namespace {

constexpr std::uint32_t kOneBits = 0x3f800000u;

constexpr std::uint32_t kBit_18063c6c0 = 0x3a83126fu;
constexpr std::uint32_t kBit_180636950 = 0x7149f2cau;
constexpr std::uint32_t kBit_18063f608 = 0x42800000u;
constexpr std::uint32_t kBit_1806370d8 = 0x42fe0000u;
constexpr std::uint32_t kBit_18063fad4 = 0x219392efu;
constexpr std::uint32_t kBit_18063fae4 = 0x3edb62f1u;
constexpr std::uint32_t kBit_18063fae8 = 0x3f7b0d65u;
constexpr std::uint32_t kBit_18063fad8 = 0x3e000000u;
constexpr std::uint32_t kBit_18063fcc0 = 0x1e3ce508u;
constexpr std::uint32_t kBit_18063fcc8 = 0x3dccccd0u;
constexpr std::uint32_t kBit_18063fccc = 0x3eb33333u;
constexpr std::uint32_t kBit_18063fcdc = 0x4038aa3bu;
constexpr std::uint32_t kBit_18063fce4 = 0x4cbebc20u;
constexpr std::uint32_t kBit_1806372a8 = 0x40000000u;
constexpr std::uint32_t kBit_1806372b4 = 0xbf800000u;
constexpr std::uint32_t kBit_1806374b4 = 0x3e800000u;
constexpr std::uint32_t kBit_1806374c0 = 0x3f333333u;
constexpr std::uint32_t kBit_1806374c8 = 0x3f666666u;
constexpr std::uint32_t kBit_1806374d8 = 0x3f866666u;
constexpr std::uint32_t kBit_1806374e8 = 0x3fc00000u;
constexpr std::uint32_t kBit_18063af64 = 0xbecccccd;
constexpr std::uint32_t kBit_18063ae30 = 0x3dcccccd;
constexpr std::uint32_t kBit_18063ae44 = 0x3f4ccccd;
constexpr std::uint32_t kBit_18063ae74 = 0x40200000u;
constexpr std::uint32_t kBit_18063ae7c = 0x40400000u;
constexpr std::uint32_t kBit_18063ae98 = 0x40800000u;
constexpr std::uint64_t kMask_180636960 = 0x7fffffffffffffffULL;
constexpr std::uint32_t kExpSelectorZeroMantissaWords[64] = {
    0x00000000u, 0x000164d2u, 0x0002cd87u, 0x00043a29u,
    0x0005aac3u, 0x00071f62u, 0x0008980fu, 0x000a14d5u,
    0x000b95c2u, 0x000d1adfu, 0x000ea43au, 0x001031dcu,
    0x0011c3d3u, 0x00135a2bu, 0x0014f4f0u, 0x0016942du,
    0x001837f0u, 0x0019e046u, 0x001b8d3au, 0x001d3edau,
    0x001ef532u, 0x0020b051u, 0x00227043u, 0x00243516u,
    0x0025fed7u, 0x0027cd94u, 0x0029a15bu, 0x002b7a3au,
    0x002d583fu, 0x002f3b79u, 0x003123f6u, 0x003311c4u,
    0x003504f3u, 0x0036fd92u, 0x0038fbafu, 0x003aff5bu,
    0x003d08a4u, 0x003f179au, 0x00412c4du, 0x004346cdu,
    0x0045672au, 0x00478d75u, 0x0049b9beu, 0x004bec15u,
    0x004e248cu, 0x00506334u, 0x0052a81eu, 0x0054f35bu,
    0x005744fdu, 0x00599d16u, 0x005bfbb8u, 0x005e60f5u,
    0x0060ccdfu, 0x00633f89u, 0x0065b907u, 0x0068396au,
    0x006ac0c7u, 0x006d4f30u, 0x006fe4bau, 0x00728177u,
    0x0075257du, 0x0077d0dfu, 0x007a83b3u, 0x007d3e0cu};

float floatFromBits(std::uint32_t bits) noexcept
{
    float value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

std::int32_t signedFromBits(std::uint32_t bits) noexcept
{
    std::int32_t value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

template <typename T>
T loadAt(const void* base, std::int64_t byteOffset) noexcept
{
    T value;
    const auto* const bytes = static_cast<const std::uint8_t*>(base);
    std::memcpy(&value, bytes + byteOffset, sizeof(value));
    return value;
}

template <typename T>
void storeAt(void* base, std::int64_t byteOffset, T value) noexcept
{
    auto* const bytes = static_cast<std::uint8_t*>(base);
    std::memcpy(bytes + byteOffset, &value, sizeof(value));
}

#if 0  // Retained original SSE/SSE2 scalar helpers.
float floatFromBits(std::uint32_t bits) noexcept
{
    return _mm_cvtss_f32(_mm_castsi128_ps(
        _mm_cvtsi32_si128(static_cast<std::int32_t>(bits))));
}
float add32(float first, float second) noexcept
{ return _mm_cvtss_f32(_mm_add_ss(_mm_set_ss(first), _mm_set_ss(second))); }
float sub32(float first, float second) noexcept
{ return _mm_cvtss_f32(_mm_sub_ss(_mm_set_ss(first), _mm_set_ss(second))); }
float mul32(float first, float second) noexcept
{ return _mm_cvtss_f32(_mm_mul_ss(_mm_set_ss(first), _mm_set_ss(second))); }
float div32(float first, float second) noexcept
{ return _mm_cvtss_f32(_mm_div_ss(_mm_set_ss(first), _mm_set_ss(second))); }
float maxss(float first, float second) noexcept
{ return _mm_cvtss_f32(_mm_max_ss(_mm_set_ss(first), _mm_set_ss(second))); }
float minss(float first, float second) noexcept
{ return _mm_cvtss_f32(_mm_min_ss(_mm_set_ss(first), _mm_set_ss(second))); }
float sqrtss(float value) noexcept
{ return _mm_cvtss_f32(_mm_sqrt_ss(_mm_set_ss(value))); }
#endif

float add32(float first, float second) noexcept
{
    return detail::AddFloat32(first, second);
}
float sub32(float first, float second) noexcept
{
    return detail::SubtractFloat32(first, second);
}
float mul32(float first, float second) noexcept
{
    return detail::MultiplyFloat32(first, second);
}
float div32(float first, float second) noexcept
{
    return detail::DivideFloat32(first, second);
}
float maxss(float first, float second) noexcept
{
    return detail::MaxFloat32SecondOnTie(first, second);
}
float minss(float first, float second) noexcept
{
    return detail::MinFloat32SecondOnTie(first, second);
}
float sqrtss(float value) noexcept
{
    return detail::SquareRootFloat32(value);
}

std::int32_t wrapMulAdd32(std::int32_t first, std::int32_t second,
                          std::int32_t addend) noexcept
{
    const std::uint32_t result =
        static_cast<std::uint32_t>(first) * static_cast<std::uint32_t>(second) +
        static_cast<std::uint32_t>(addend);
    return signedFromBits(result);
}

void* byteOffset(void* base, std::int64_t offset) noexcept
{
    return static_cast<void*>(static_cast<std::uint8_t*>(base) + offset);
}

float approximateExp2SelectorZero(float input) noexcept
{
    const float biased = add32(input, floatFromBits(kBit_1806370d8));
    const std::int32_t exponentWord = detail::TruncateFloatToInt32(biased);
    const std::uint32_t exponentBits =
        static_cast<std::uint32_t>(exponentWord) << 23;
    const std::int32_t exponentMinusBias = signedFromBits(
        static_cast<std::uint32_t>(exponentWord) - 0x7fu);
    const float exponentAsFloat = static_cast<float>(exponentMinusBias);
    const float fraction = sub32(input, exponentAsFloat);
    const float scaledFraction = mul32(
        fraction, floatFromBits(kBit_18063f608));
    const std::int32_t tableIndex = detail::TruncateFloatToInt32(scaledFraction);
    const std::uint32_t resultBits =
        kExpSelectorZeroMantissaWords[static_cast<std::uint32_t>(tableIndex)] |
        exponentBits;
    return floatFromBits(resultBits);
}

float approximatePowerDbValue(float value)
{
    return ApproximatePowerDb(&value);
}

float sumFloatRange(const float* values, std::int32_t count) noexcept
{
    float output = 0.0f;
    (void)SumPsychoacousticFloatRange(
        values, static_cast<std::uint32_t>(count), &output);
    return output;
}

float pairedCorrelationSelectorZero(
    std::int32_t start, std::int32_t end,
    const float* valuesA, const float* valuesB) noexcept
{
    float numerator = 0.0f;
    float previousNumerator = 0.0f;
    float energyA = floatFromBits(kBit_18063fad4);
    float energyB = floatFromBits(kBit_18063fad4);
    std::int32_t cursor = start;

    if (start < end) {
        const std::uint32_t count = static_cast<std::uint32_t>(end - start);
        if (count > 3u) {
            std::uint32_t blocks = ((count - 4u) >> 2) + 1u;
            const std::uint32_t blockEnd =
                static_cast<std::uint32_t>(start) + blocks * 4u;
            while (blocks != 0u) {
                const float a0 = valuesA[cursor + 0];
                const float b0 = valuesB[cursor + 0];
                const float b1 = valuesB[cursor + 1];
                const float a1 = valuesA[cursor + 1];
                const float b2 = valuesB[cursor + 2];
                const float a2 = valuesA[cursor + 2];
                const float b3 = valuesB[cursor + 3];
                const float a3 = valuesA[cursor + 3];

                const float rootA0 = sqrtss(a0);
                const float rootB0 = sqrtss(b0);
                const float rootA1 = sqrtss(a1);
                const float rootB1 = sqrtss(b1);
                const float rootA2 = sqrtss(a2);
                const float rootB2 = sqrtss(b2);
                const float rootA3 = sqrtss(a3);
                const float rootB3 = sqrtss(b3);

                numerator = mul32(rootA0, rootB0);
                numerator = add32(numerator, previousNumerator);
                numerator = add32(numerator, mul32(rootA1, rootB1));
                numerator = add32(numerator, mul32(rootA2, rootB2));
                numerator = add32(numerator, mul32(rootA3, rootB3));

                energyA = add32(a0, energyA);
                energyA = add32(energyA, a1);
                energyA = add32(energyA, a2);
                energyA = add32(energyA, a3);
                energyB = add32(b0, energyB);
                energyB = add32(energyB, b1);
                energyB = add32(energyB, b2);
                energyB = add32(energyB, b3);
                previousNumerator = numerator;
                cursor += 4;
                --blocks;
            }
            cursor = static_cast<std::int32_t>(blockEnd);
        }
        while (cursor < end) {
            const float valueB = valuesB[cursor];
            const float valueA = valuesA[cursor];
            const float rootB = sqrtss(valueB);
            const float rootA = sqrtss(valueA);
            energyA = add32(energyA, valueA);
            energyB = add32(energyB, valueB);
            numerator = add32(numerator, mul32(rootB, rootA));
            ++cursor;
        }
    }

    const float rootB = sqrtss(energyB);
    const float rootA = sqrtss(energyA);
    return div32(numerator, mul32(rootB, rootA));
}

float refineCorrelationWithPower(
    float correlation, const PamChannelToolBindings& bindings)
{
    float clamped = floatFromBits(kBit_1806372b4);
    if (clamped <= correlation)
        clamped = correlation;
    float bounded = floatFromBits(kOneBits);
    if (clamped <= bounded)
        bounded = clamped;
    const float base = sub32(floatFromBits(kBit_1806374d8), bounded);
    const float powered = bindings.power(base, floatFromBits(kBit_18063af64));
    const float offset = sub32(powered, floatFromBits(kBit_18063fae8));
    const float scaled = mul32(offset, floatFromBits(kBit_18063fae4));
    float result = 0.0f;
    if (0.0f <= scaled)
        result = scaled;
    return result;
}

void process410A80(void* workA, void* workB, void* payload)
{
    const float epsilon = floatFromBits(kBit_18063c6c0);
    const std::int32_t bandCount = loadAt<std::int32_t>(payload, 0x2718);
    const auto* const longBoundaries =
        loadAt<const std::uint16_t*>(payload, 0x2720);
    const auto* const sourceA = loadAt<const float*>(workA, 8);
    const auto* const sourceB = loadAt<const float*>(workB, 8);
    float longDb[52] = {};
    float shortDb[16] = {};
    std::uint8_t changed[56] = {};

    std::uint16_t previous = 0;
    const float powerScale = floatFromBits(kBit_1806374e8);
    for (std::int32_t index = 0; index < bandCount; ++index) {
        const std::uint16_t boundary = longBoundaries[index + 1];
        const auto count = static_cast<std::int16_t>(
            static_cast<std::uint16_t>(boundary - previous));
        const float sumA = sumFloatRange(sourceA + previous, count);
        const float sumB = sumFloatRange(sourceB + previous, count);

        const float oldA = loadAt<float>(payload, 0x15dc + index * 4);
        const float oldB = loadAt<float>(payload, 0x16ac + index * 4);
        const float doubledA = add32(oldA, oldA);
        if (doubledA < sumA || add32(oldB, oldB) < sumB)
            changed[index] = 1;
        storeAt(payload, 0x15dc + index * 4, sumA);
        storeAt(payload, 0x16ac + index * 4, sumB);

        const float numerator = add32(sumA, epsilon);
        const float denominator = add32(sumB, epsilon);
        const float ratio = div32(numerator, denominator);
        longDb[index] = approximatePowerDbValue(ratio);
        previous = boundary;
    }

    const std::int32_t shortBandCount =
        loadAt<std::int32_t>(payload, 0x2728);
    const auto* const shortBoundaries =
        loadAt<const std::int16_t*>(payload, 0x2730);
    previous = 0;
    for (std::int32_t index = 0; index < shortBandCount; ++index) {
        const std::int32_t scaledBoundary =
            static_cast<std::int32_t>(shortBoundaries[index + 1]) * 8;
        const std::uint16_t boundary =
            static_cast<std::uint16_t>(scaledBoundary);
        const auto count = static_cast<std::int16_t>(
            static_cast<std::uint16_t>(boundary - previous));
        const float sumA = sumFloatRange(sourceA + previous, count);
        const float sumB = sumFloatRange(sourceB + previous, count);
        const float ratio = div32(add32(sumA, epsilon), add32(sumB, epsilon));
        shortDb[index] = approximatePowerDbValue(ratio);
        previous = boundary;
    }

    const std::int32_t mode = loadAt<std::int32_t>(workA, 0x5c0);
    if (static_cast<std::uint32_t>(mode) - 1u < 2u) {
        std::int32_t index = 0;
        while (index < bandCount) {
            const std::uint16_t group =
                loadAt<std::uint16_t>(payload, 0x26b0 + index * 2);
            float peak = 0.0f;
            do {
                const float difference = sub32(
                    shortDb[group], longDb[index]);
                /* Retained SSE2 absolute-value conversion, disabled:
                const double widened = _mm_cvtsd_f64(_mm_cvtss_sd(
                    _mm_setzero_pd(), _mm_set_ss(difference)));
                const __m128d absolute = _mm_and_pd(
                    _mm_set_sd(widened),
                    _mm_castsi128_pd(_mm_cvtsi64_si128(
                        static_cast<long long>(kMask_180636960))));
                const float magnitude = _mm_cvtss_f32(_mm_cvtsd_ss(
                    _mm_setzero_ps(), absolute));
                */
                const double widened = static_cast<double>(difference);
                std::uint64_t magnitudeBits;
                std::memcpy(&magnitudeBits, &widened, sizeof(magnitudeBits));
                magnitudeBits &= kMask_180636960;
                double absolute;
                std::memcpy(&absolute, &magnitudeBits, sizeof(absolute));
                const float magnitude = static_cast<float>(absolute);
                if (peak < magnitude && changed[index] == 0)
                    peak = magnitude;
                ++index;
            } while (index < bandCount &&
                     loadAt<std::uint16_t>(payload, 0x26b0 + index * 2) == group);
            const float rooted = sqrtss(peak);
            storeAt(payload, 0x1970 + static_cast<std::int64_t>(group) * 4,
                    mul32(rooted, powerScale));
        }
    } else {
        for (std::int32_t index = 0; index < shortBandCount; ++index)
            storeAt(payload, 0x1970 + index * 4, 0.0f);
    }
}

void process410DD0(
    void* workA, void* workB, void* payload,
    const PamChannelToolBindings& bindings)
{
    const auto* const boundaryTable =
        loadAt<const std::uint16_t*>(payload, 0x2720);
    const std::int32_t groupCount = loadAt<std::int32_t>(payload, 0x2718);
    const float* const* const pairA =
        loadAt<const float* const*>(workA, 0x9c0);
    const void* const firstPairValue = pairA[0];
    const void* const secondPairValue = pairA[1];
    const float* const valuesA = loadAt<const float*>(workA, 8);
    const float* const valuesB = loadAt<const float*>(workB, 8);
    const auto* const blendFlagsA =
        loadAt<const std::uint8_t*>(payload, 0x29f0);
    const auto* const blendFlagsB =
        loadAt<const std::uint8_t*>(payload, 0x29f8);
    const float blendA = floatFromBits(kBit_1806374c8);
    const float blendB = floatFromBits(kBit_18063fcc8);
    const std::int32_t previousCount = loadAt<std::int32_t>(payload, 0x29e8);

    std::uint32_t index = 0;
    std::uint32_t next = 0;
    while (static_cast<std::int32_t>(next) < groupCount - 1) {
        next = index + 2u;
        std::uint32_t endIndex = static_cast<std::uint32_t>(groupCount);
        if (static_cast<std::int32_t>(next) <= groupCount)
            endIndex = index + 2u;
        const std::int32_t start = boundaryTable[index];
        const std::int32_t end = boundaryTable[endIndex];
        float correlation = bindings.stereoSelection != nullptr &&
                            bindings.stereoSelection->cpuSelector > 0
            ? ComputePamNormalizedCorrelation(start, end, valuesA, valuesB,
                                               *bindings.stereoSelection)
            : pairedCorrelationSelectorZero(start, end, valuesA, valuesB);
        if (firstPairValue == secondPairValue) {
            float nonnegative = 0.0f;
            if (0.0f <= correlation)
                nonnegative = correlation;
            correlation = sqrtss(nonnegative);
        }
        correlation = refineCorrelationWithPower(correlation, bindings);

        float output = correlation;
        if (static_cast<std::int32_t>(index) <= previousCount &&
            blendFlagsA[index] == blendFlagsB[index] &&
            blendFlagsA[index + 1u] == blendFlagsB[index + 1u]) {
            const float old = loadAt<float>(payload, 0x2738 + index * 4u);
            output = add32(mul32(old, blendA), mul32(correlation, blendB));
        }
        storeAt(payload, 0x2738 + static_cast<std::int64_t>(index) * 4, output);
        storeAt(payload, 0x273c + static_cast<std::int64_t>(index) * 4, output);
        index = next;
    }
    storeAt(payload, 0x29e8, groupCount);
}

void process410730(void* workA, void* workB, void* payload)
{
    const float averageScale = floatFromBits(kBit_18063fad8);
    const float epsilon = floatFromBits(kOneBits);
    const std::int32_t shortBandCount =
        loadAt<std::int32_t>(payload, 0x2728);
    const auto* const shortBoundaries =
        loadAt<const std::uint16_t*>(payload, 0x2730);
    const auto* const pointerSetA =
        loadAt<const std::uint8_t*>(workA, 0x10);
    const auto* const pointerSetB =
        loadAt<const std::uint8_t*>(workB, 0x10);
    const float* const* const pairA =
        loadAt<const float* const*>(workA, 0x9c0);
    const void* const firstPairValue = pairA[0];
    const void* const secondPairValue = pairA[1];

    std::uint16_t previous = 0;
    for (std::int32_t band = 0; band < shortBandCount; ++band) {
        const std::uint16_t boundary = shortBoundaries[band + 1];
        const auto count = static_cast<std::uint16_t>(boundary - previous);
        float values[8];
        float sumDb = 0.0f;
        for (std::uint32_t lane = 0; lane < 8u; ++lane) {
            const float* const valuesA =
                loadAt<const float*>(pointerSetA, lane * 8u);
            const float* const valuesB =
                loadAt<const float*>(pointerSetB, lane * 8u);
            const float sumA = sumFloatRange(valuesA + previous, count);
            const float sumB = sumFloatRange(valuesB + previous, count);
            const float ratio = div32(add32(sumA, epsilon), add32(sumB, epsilon));
            values[lane] = approximatePowerDbValue(ratio);
            sumDb = add32(sumDb, values[lane]);
        }

        const float mean = mul32(sumDb, averageScale);
        const float lastDelta = sub32(values[7], mean);
        float variance = mul32(sub32(values[0], mean), sub32(values[0], mean));
        variance = add32(variance, 0.0f);
        for (std::uint32_t lane = 1; lane < 7u; ++lane) {
            const float delta = sub32(values[lane], mean);
            variance = add32(variance, mul32(delta, delta));
        }
        variance = add32(variance, mul32(lastDelta, lastDelta));
        const float rooted = sqrtss(mul32(variance, averageScale));
        const float output = firstPairValue == secondPairValue
            ? mul32(rooted, floatFromBits(kBit_1806374c0)) : rooted;
        storeAt(payload, 0x19ac + static_cast<std::int64_t>(band) * 4, output);
        previous = boundary;
    }
}

    void process40F040(
    void* payload, void* workA, void* workB,
    const PamChannelToolBindings& bindings)
{
    const float one = floatFromBits(kOneBits);
    const float multiplier = floatFromBits(kBit_1806374e8);
    const float coefficientA = floatFromBits(kBit_18063fccc);
    const float coefficientB = floatFromBits(kBit_18063ae7c);
    const float thresholdScale = floatFromBits(kBit_1806374b4);
    const float floorCount = floatFromBits(kBit_18063fcc0);
    const float outputScale = floatFromBits(kBit_18063fcdc);
    const float exponentCap = floatFromBits(kBit_1806370d8);
    const float baseRatio = loadAt<float>(payload, 0x19e8);
    const float ratioFloor = mul32(baseRatio, coefficientA);
    const float ratioCeiling = mul32(baseRatio, coefficientB);
    const float inverseFloor = div32(one, ratioFloor);
    const float inverseCeiling = div32(one, ratioCeiling);
    const std::int32_t mode = loadAt<std::int32_t>(workA, 0x5c0);
    const bool gateEnabled = loadAt<std::uint8_t>(payload, 0x2a00) == 0;
    const bool specialRoute = gateEnabled && mode != 2 &&
        loadAt<std::uint8_t>(workA, 0x9d0) != 0 &&
        loadAt<std::uint8_t>(workB, 0x9d0) != 0;

    float specialScale = 0.0f;
    float inverseSpecialScale = 0.0f;
    if (specialRoute) {
        specialScale = mul32(baseRatio, multiplier);
        inverseSpecialScale = div32(one, specialScale);
    }
    if (gateEnabled)
        process410A80(workA, workB, payload);

    if (mode == 2) {
        process410DD0(workA, workB, payload, bindings);
        const std::int32_t bandCount = loadAt<std::int32_t>(payload, 0x2718);
        std::int32_t lastBand = bandCount - 1;
        std::uint16_t bandEnd = loadAt<std::uint16_t>(
            payload, 0x26b0 + static_cast<std::int64_t>(lastBand) * 2);
        while (loadAt<std::int32_t>(workA, 0x5d0) < static_cast<std::int32_t>(bandEnd)) {
            --lastBand;
            bandEnd = loadAt<std::uint16_t>(
                payload, 0x26b0 + static_cast<std::int64_t>(lastBand) * 2);
        }
        storeAt(payload, 0x29e8, lastBand);

        std::int32_t band = 0;
        std::int32_t runStart = 0;
        // Native lVar13/R10 starts at one once, then carries the peak cursor
        // across groups; only the first group's first band is skipped.
        std::int32_t runEnd = 1;
        while (band < bandCount) {
            const std::uint16_t group =
                loadAt<std::uint16_t>(payload, 0x26b0 + band * 2);
            float peak = 0.0f;
            if (runEnd < bandCount &&
                loadAt<std::uint16_t>(payload, 0x26b0 + runEnd * 2) == group) {
                float current = 0.0f;
                do {
                    const float sample = loadAt<float>(
                        payload, 0x132c + static_cast<std::int64_t>(runEnd) * 4);
                    current = maxss(sample, current);
                    ++runEnd;
                } while (runEnd < bandCount &&
                         loadAt<std::uint16_t>(payload, 0x26b0 + runEnd * 2) == group);
                peak = current;
            }
            float numerator = 0.0f;
            float denominator = floorCount;
            std::int32_t index = runStart;
            while (index < runEnd) {
                const float threshold = mul32(peak, thresholdScale);
                const float sample = loadAt<float>(
                    payload, 0x132c + static_cast<std::int64_t>(index) * 4);
                if (threshold < sample) {
                    numerator = add32(numerator, loadAt<float>(
                        payload, 0x2738 + static_cast<std::int64_t>(index) * 4));
                    denominator = add32(denominator, one);
                }
                ++index;
            }
            storeAt(payload, 0x2808 + static_cast<std::int64_t>(group) * 4,
                    div32(numerator, denominator));
            runStart = runEnd;
            band = runEnd;
        }

        const std::int32_t rowCount = loadAt<std::int32_t>(workA, 0x5d4);
        const std::int32_t width = loadAt<std::int32_t>(workA, 0x5d0);
        for (std::int32_t row = 1; row < rowCount; ++row) {
            for (std::int32_t column = 0; column < width; ++column) {
                const float firstRow = loadAt<float>(
                    payload, 0x2808 + static_cast<std::int64_t>(column) * 4);
                storeAt(payload, 0x2808 + static_cast<std::int64_t>(row) * 0x3c +
                    static_cast<std::int64_t>(column) * 4, firstRow);
            }
        }
    } else {
        if (specialRoute)
            process410730(workA, workB, payload);
        process410DD0(workA, workB, payload, bindings);
        storeAt(payload, 0x29e8, loadAt<std::int32_t>(workA, 0x5d0));
    }

    const std::int32_t rows = loadAt<std::int32_t>(workA, 0x5d4);
    const std::int32_t width = loadAt<std::int32_t>(workA, 0x5d0);
    const std::int32_t stride = loadAt<std::int32_t>(workA, 0x5cc);
    const float upperLimit = floatFromBits(kBit_18063fce4);
    for (std::int32_t row = 0; row < rows; ++row) {
        const std::int64_t tableOffset = mode == 2
            ? 0x2808 + static_cast<std::int64_t>(row) * 0x3c : 0x2738;
        for (std::int32_t column = 0; column < width; ++column) {
            const std::int32_t index = wrapMulAdd32(stride, row, column);
            const std::int64_t linearIndex = static_cast<std::int64_t>(index);
            const std::int64_t tableByteOffset = tableOffset +
                static_cast<std::int64_t>(column) * 4;
            float value = loadAt<float>(payload, tableByteOffset);
            if (one < value) {
                storeAt(payload, tableByteOffset, one);
                value = one;
            }
            value = mul32(sub32(sub32(one, value), ratioFloor), inverseFloor);

            if (loadAt<std::uint8_t>(payload, 0x2a00) == 0) {
                const std::uint16_t group = loadAt<std::uint16_t>(
                    payload, 0x26b0 + static_cast<std::int64_t>(column) * 2);
                const float reference = mode == 2
                    ? loadAt<float>(payload, 0x1970 +
                        static_cast<std::int64_t>(column) * 4)
                    : loadAt<float>(payload, 0x1970 +
                        static_cast<std::int64_t>(group) * 4);
                const float candidate = mul32(
                    sub32(reference, ratioCeiling), inverseCeiling);
                if (value <= candidate)
                    value = candidate;
                if (specialRoute) {
                    const float special = mul32(
                        sub32(loadAt<float>(payload, 0x19ac +
                            static_cast<std::int64_t>(group) * 4), specialScale),
                        inverseSpecialScale);
                    if (value <= special)
                        value = special;
                }
            } else {
                value = mul32(value, multiplier);
            }

            const float scaled = mul32(value, outputScale);
            const float exponentInput = minss(exponentCap, scaled);
            const float encoded = approximateExp2SelectorZero(exponentInput);
            const float excess = sub32(encoded, one);
            const float nonnegative = maxss(0.0f, excess);
            const float bounded = minss(upperLimit, nonnegative);
            storeAt(payload, 0x1e24 + linearIndex * 4, bounded);
        }
    }
}

float ratioForStereoPath(void* payload, const void* encodingA,
                         const void* encodingB, std::int64_t index)
{
    const float denominatorA = loadAt<float>(encodingA, index * 4);
    const float denominatorB = loadAt<float>(encodingB, index * 4);
    const float denominator = add32(
        add32(denominatorA, denominatorB), floatFromBits(kBit_18063ae30));
    const float numerator = add32(
        loadAt<float>(payload, 0x1790 + index * 4),
        floatFromBits(kBit_18063ae30));
    const float ratio = div32(numerator, denominator);
    return sub32(maxss(floatFromBits(kBit_18063ae44), ratio),
                 floatFromBits(kOneBits));
}

float metricForStereoPath(void* payload, std::int64_t index,
                          std::int32_t state, std::int32_t candidate)
{
    float metric = 0.0f;
    if (candidate == 1) {
        metric = mul32(loadAt<float>(payload, 0x1e24 + index * 4),
                       floatFromBits(kBit_18063ae74));
        metric = add32(metric, loadAt<float>(payload, 0x21e4 + index * 4));
        const auto* const tags = loadAt<const std::uint8_t*>(payload, 0x29f0);
        if (static_cast<std::uint8_t>(tags[index] - 1u) < 2u)
            metric = add32(metric, floatFromBits(kBit_1806372a8));
    }
    if (state != -1 && state != 2 && state != candidate) {
        float statePenalty = loadAt<float>(payload, 0x2004 + index * 4);
        if (candidate != 1)
            statePenalty = mul32(statePenalty, floatFromBits(kBit_18063ae30));
        metric = add32(statePenalty, metric);
        metric = add32(metric, 0.0f);
    }
    return metric;
}

float seedStereoCost(void* payload, const void* encodingA,
                     const void* encodingB, std::int64_t index,
                     std::int32_t previousState, std::int32_t candidate)
{
    const float ratio = candidate == 1
        ? ratioForStereoPath(payload, encodingA, encodingB, index) : 0.0f;
    const float metric = metricForStereoPath(
        payload, index, previousState, candidate);
    return add32(mul32(metric, floatFromBits(kBit_18063ae30)), ratio);
}

void process410F90(void* payload, void* encodingA, void* encodingB, void* workA)
{
    const std::int32_t rowCount = loadAt<std::int32_t>(workA, 0x5d4);
    if (rowCount <= 0)
        return;

    const std::int32_t stride = loadAt<std::int32_t>(workA, 0x5cc);
    const std::int32_t width = loadAt<std::int32_t>(workA, 0x5d0);
    const std::int32_t rowSkipBits = signedFromBits(
        static_cast<std::uint32_t>(stride) - static_cast<std::uint32_t>(width));
    const std::int64_t rowSkip = static_cast<std::int64_t>(rowSkipBits);
    std::int32_t previousMode = loadAt<std::int32_t>(payload, 0x1328);
    const std::int32_t mappingCount = loadAt<std::int32_t>(payload, 0x2718);
    const std::int32_t stateCount = loadAt<std::int32_t>(payload, 0x2728);
    std::int64_t rowStart = 0;
    const float zero = 0.0f;
    const float tenth = floatFromBits(kBit_18063ae30);
    const float metricBias = floatFromBits(kBit_18063ae98);
    const float initialCost = floatFromBits(kBit_180636950);
    const float quarter = floatFromBits(kBit_1806374b4);
    const std::int32_t missingState = -1;

    for (std::int32_t row = 0; row < rowCount; ++row) {
        const std::int32_t mode = loadAt<std::int32_t>(workA, 0x5c0);
        if ((mode == 2) != (previousMode == 2)) {
            if (previousMode == 2) {
                std::int32_t mappedStates[52];
                for (std::int32_t index = 0; index < mappingCount; ++index) {
                    const std::uint16_t group = loadAt<std::uint16_t>(
                        payload, 0x26b0 + static_cast<std::int64_t>(index) * 2);
                    mappedStates[index] = loadAt<std::int32_t>(
                        payload, 0x1258 + static_cast<std::int64_t>(group) * 4);
                }
                std::memmove(byteOffset(payload, 0x1258), mappedStates,
                    static_cast<std::size_t>(mappingCount) * sizeof(std::int32_t));
            } else {
                std::int32_t groupStates[18];
                std::int32_t index = 0;
                while (index < mappingCount) {
                    const std::uint16_t group = loadAt<std::uint16_t>(
                        payload, 0x26b0 + static_cast<std::int64_t>(index) * 2);
                    std::int32_t end = index;
                    float groupMaximum = zero;
                    do {
                        const float sample = loadAt<float>(
                            payload, 0x150c + static_cast<std::int64_t>(end) * 4);
                        groupMaximum = maxss(sample, groupMaximum);
                        ++end;
                    } while (end < mappingCount && loadAt<std::uint16_t>(
                        payload, 0x26b0 + static_cast<std::int64_t>(end) * 2) == group);
                    const float threshold = mul32(groupMaximum, quarter);
                    std::int32_t selected = missingState;
                    for (std::int32_t band = index; band < end; ++band) {
                        const std::int32_t prior = loadAt<std::int32_t>(
                            payload, 0x1258 + static_cast<std::int64_t>(band) * 4);
                        if (selected == prior)
                            continue;
                        const float sample = loadAt<float>(
                            payload, 0x150c + static_cast<std::int64_t>(band) * 4);
                        if (!(sample > threshold))
                            continue;
                        if (selected == missingState)
                            selected = prior;
                        else if (prior != missingState)
                            selected = 2;
                    }
                    groupStates[group] = selected;
                    index = end;
                }
                std::memmove(byteOffset(payload, 0x1258), groupStates,
                    static_cast<std::size_t>(stateCount) * sizeof(std::int32_t));
            }
        }

        const std::int32_t previousState = loadAt<std::int32_t>(payload, 0x1258);
        float previousCosts[2];
        for (std::int32_t candidate = 0; candidate < 2; ++candidate) {
            previousCosts[candidate] = seedStereoCost(
                payload, encodingA, encodingB, rowStart, previousState, candidate);
        }

        const std::int64_t decisionBase = rowStart;
        if (width < 2) {
            const std::int32_t selected =
                !(previousCosts[1] > previousCosts[0]) ? 1 : 0;
            storeAt(payload, 0x11e0 + decisionBase, static_cast<std::uint8_t>(selected));
            storeAt(payload, 0x1258, selected);
            for (std::int32_t index = 1; index < 52; ++index)
                storeAt(payload, 0x1258 + static_cast<std::int64_t>(index) * 4,
                        missingState);
        } else {
            std::int32_t backtrack[104];
            for (std::int32_t column = 1; column < width; ++column) {
                const std::int32_t state = loadAt<std::int32_t>(
                    payload, 0x1258 + static_cast<std::int64_t>(column) * 4);
                float nextCosts[2] = {initialCost, initialCost};
                for (std::int32_t candidate = 0; candidate < 2; ++candidate) {
                    float best = initialCost;
                    std::int32_t bestPrevious = 0;
                    for (std::int32_t predecessor = 0; predecessor < 2; ++predecessor) {
                        float ratio = candidate == 1
                            ? ratioForStereoPath(payload, encodingA, encodingB,
                                                 rowStart + column)
                            : zero;
                        if (candidate != predecessor) {
                            const float denominatorA = loadAt<float>(
                                encodingA, (rowStart + column) * 4);
                            const float denominatorB = loadAt<float>(
                                encodingB, (rowStart + column) * 4);
                            const float denominator = add32(
                                add32(denominatorA, denominatorB), tenth);
                            ratio = add32(ratio, div32(metricBias, denominator));
                        }
                        const float metric = metricForStereoPath(
                            payload, rowStart + column, state, candidate);
                        const float cost = add32(
                            add32(previousCosts[predecessor], ratio),
                            mul32(metric, tenth));
                        if (cost < best) {
                            best = cost;
                            bestPrevious = predecessor;
                        }
                    }
                    nextCosts[candidate] = best;
                    backtrack[column * 2 + candidate] = bestPrevious;
                }
                previousCosts[0] = nextCosts[0];
                previousCosts[1] = nextCosts[1];
            }

            float best = initialCost;
            std::int32_t selected = 0;
            for (std::int32_t state = 0; state < 2; ++state) {
                if (previousCosts[state] < best) {
                    best = previousCosts[state];
                    selected = state;
                }
            }
            for (std::int32_t index = width; index < 52; ++index)
                storeAt(payload, 0x1258 + static_cast<std::int64_t>(index) * 4,
                        missingState);
            for (std::int32_t column = width - 1; column >= 0; --column) {
                storeAt(payload, 0x11e0 + decisionBase + column,
                        static_cast<std::uint8_t>(selected));
                storeAt(payload, 0x1258 + static_cast<std::int64_t>(column) * 4,
                        selected);
                if (column != 0)
                    selected = backtrack[column * 2 + selected];
            }
        }
        // Native consumes the first band plus every DP column before adding
        // (stride-width), and uses the current mode for subsequent row history.
        rowStart += static_cast<std::int64_t>(width > 0 ? width : 1) + rowSkip;
        previousMode = mode;
    }
}

}  // namespace

void* ProcessPamStereoRefinement(
    void* payload, void* encodingA, void* encodingB,
    void* workA, void* workB,
    const PamChannelToolBindings& bindings)
{
    process40F040(payload, workA, workB, bindings);

    const std::int32_t rows = loadAt<std::int32_t>(workA, 0x5d4);
    for (std::int32_t row = 0; row < rows; ++row) {
        for (std::int32_t column = 0;
             column < loadAt<std::int32_t>(workA, 0x5d0); ++column) {
            const std::int32_t stride = loadAt<std::int32_t>(workA, 0x5cc);
            const std::int32_t index = wrapMulAdd32(stride, row, column);
            const std::int64_t elementOffset = static_cast<std::int64_t>(index) * 4;
            const std::int32_t bandStart = loadAt<std::int32_t>(
                workA, 0x7d8 + elementOffset);
            const std::int32_t bandWidth = loadAt<std::int32_t>(
                workA, 0x5f8 + elementOffset);
            const auto* const bandValues = static_cast<const float*>(
                byteOffset(payload, static_cast<std::int64_t>(bandStart) * 4));
            const auto* const bandThreshold = static_cast<const float*>(
                byteOffset(payload, 0x1000 + elementOffset));
            auto* const measure = static_cast<float*>(
                byteOffset(payload, 0x1790 + elementOffset));
            const std::int32_t metricSelector = bindings.stereoSelection != nullptr
                ? bindings.stereoSelection->cpuSelector : 0;
            void* const error = DispatchPamBandProduct(
                bandValues, bandThreshold, bandWidth, measure,
                bindings.errorFactory, metricSelector);
            if (error != nullptr) {
                static constexpr char fileName[] =
                    "d:\\bwa\\c21549c5-e2f3-0\\coreaudiowin-50.3\\srcroot\\source\\audiocodecs\\source\\audiocodecs\\codecs\\mpeg4\\aacencoder\\intensity.c";
                return bindings.errorReporter(
                    fileName, 0x7c1, nullptr, error);
            }
        }
    }

    process410F90(payload, encodingA, encodingB, workA);
    return nullptr;
}

}  // namespace catb::aac::recovered
