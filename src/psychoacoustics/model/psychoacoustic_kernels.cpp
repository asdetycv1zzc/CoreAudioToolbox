#include "psychoacoustic_kernels.h"
#include "detail/portable_numeric.h"

#include <cstdint>
// #include <emmintrin.h>  // Retained CPU-specific dependencies.
// #include <xmmintrin.h>

namespace {

static_assert(sizeof(float) == 4, "recovered power approximation requires binary32-sized float");
static_assert(sizeof(double) == 8, "recovered energy kernels require binary64-sized double");
static_assert(sizeof(int) == 4, "recovered energy kernels require 32-bit int");
static_assert(sizeof(std::uint32_t) == 4, "recovered power approximation requires 32-bit words");

std::int32_t signedFromBits(std::uint32_t bits)
{
    const std::int64_t value = static_cast<std::int64_t>(bits);
    return static_cast<std::int32_t>(bits <= 0x7FFFFFFFu ? value : value - 0x100000000LL);
}

std::int32_t arithmeticShiftRight23(std::uint32_t bits)
{
    std::uint32_t shifted = bits >> 23;
    if ((bits & 0x80000000u) != 0)
        shifted |= 0xFFFFFE00u;
    return signedFromBits(shifted);
}

std::uint32_t readLittleEndianFloatBits(const float* value)
{
    const unsigned char* const bytes = reinterpret_cast<const unsigned char*>(value);
    return static_cast<std::uint32_t>(bytes[0]) |
           (static_cast<std::uint32_t>(bytes[1]) << 8) |
           (static_cast<std::uint32_t>(bytes[2]) << 16) |
           (static_cast<std::uint32_t>(bytes[3]) << 24);
}

float floatFromBits(std::uint32_t bits)
{
    float result;
    unsigned char* const bytes = reinterpret_cast<unsigned char*>(&result);
    bytes[0] = static_cast<unsigned char>(bits);
    bytes[1] = static_cast<unsigned char>(bits >> 8);
    bytes[2] = static_cast<unsigned char>(bits >> 16);
    bytes[3] = static_cast<unsigned char>(bits >> 24);
    return result;
}

#if 0  // Retained original scalar SSE/SSE2 helper implementations.
float multiplyScalar(float first, float second)
{ return _mm_cvtss_f32(_mm_mul_ss(_mm_set_ss(first), _mm_set_ss(second))); }
float addScalar(float first, float second)
{ return _mm_cvtss_f32(_mm_add_ss(_mm_set_ss(first), _mm_set_ss(second))); }
float subtractScalar(float first, float second)
{ return _mm_cvtss_f32(_mm_sub_ss(_mm_set_ss(first), _mm_set_ss(second))); }
float maxSecond(float first, float second)
{ return _mm_cvtss_f32(_mm_max_ss(_mm_set_ss(first), _mm_set_ss(second))); }
float minSecond(float first, float second)
{ return _mm_cvtss_f32(_mm_min_ss(_mm_set_ss(first), _mm_set_ss(second))); }
float divideScalar(float first, float second)
{ return _mm_cvtss_f32(_mm_div_ss(_mm_set_ss(first), _mm_set_ss(second))); }
double minSecondDouble(double first, double second)
{ return _mm_cvtsd_f64(_mm_min_sd(_mm_set_sd(first), _mm_set_sd(second))); }
double multiplyDouble(double first, double second)
{ return _mm_cvtsd_f64(_mm_mul_sd(_mm_set_sd(first), _mm_set_sd(second))); }
#endif

float multiplyScalar(float first, float second)
{
    return catb::aac::recovered::detail::MultiplyFloat32(first, second);
}
float addScalar(float first, float second)
{
    return catb::aac::recovered::detail::AddFloat32(first, second);
}
float subtractScalar(float first, float second)
{
    return catb::aac::recovered::detail::SubtractFloat32(first, second);
}

std::uint32_t arithmeticShiftRight2(std::int32_t value)
{
    const std::uint32_t bits = static_cast<std::uint32_t>(value);
    std::uint32_t shifted = bits >> 2;
    if ((bits & 0x80000000u) != 0)
        shifted |= 0xC0000000u;
    return shifted;
}

float maxSecond(float first, float second)
{
    return catb::aac::recovered::detail::MaxFloat32SecondOnTie(first, second);
}

float minSecond(float first, float second)
{
    return catb::aac::recovered::detail::MinFloat32SecondOnTie(first, second);
}

float divideScalar(float numerator, float denominator)
{
    return catb::aac::recovered::detail::DivideFloat32(numerator, denominator);
}

double minSecondDouble(double first, double second)
{
    return catb::aac::recovered::detail::MinFloat64SecondOnTie(first, second);
}

double multiplyDouble(double first, double second)
{
    return catb::aac::recovered::detail::MultiplyFloat64(first, second);
}

}  // namespace

namespace catb::aac::recovered {

float ApproximatePowerDb(
    const float* value,
    const ApproximatePowerDbTableBindings& tables)
{
    const std::uint32_t bits = readLittleEndianFloatBits(value);
    const std::int32_t signedExponent = arithmeticShiftRight23(bits);
    const std::uint32_t mantissaIndex = (bits >> 16) & 0x7Fu;
    const float exponent = static_cast<float>(signedExponent - 127);
    const float scaledExponent = multiplyScalar(exponent, floatFromBits(tables.dbPerOctaveBits));
    const float mantissaOffset = floatFromBits(tables.mantissaOffsetBits[mantissaIndex]);
    return addScalar(scaledExponent, mantissaOffset);
}

void* AccumulateClampedBandProduct(
    const float* bandValues,
    const float* bandThreshold,
    int bandWidth,
    float* outMeasure,
    const ClampedBandProductBindings& bindings)
{
    static const char sourceFile[] =
        "d:\\bwa\\c21549c5-e2f3-0\\coreaudiowin-50.3\\srcroot\\source\\audiocodecs\\source\\audiocodecs\\codecs\\mpeg4\\aacencoder\\aux_func.c";

    if (*bandThreshold <= bindings.minimumThreshold) {
        return bindings.errorFactory(
            sourceFile, 0xE3, nullptr, " threshold <= FLT_MIN");
    }
    if (bandWidth <= 0) {
        return bindings.errorFactory(
            sourceFile, 0xE7, nullptr, " zero sfb width");
    }

    const float scaleNumerator = static_cast<float>(bandWidth);
    const float scaleQuotient = divideScalar(scaleNumerator, *bandThreshold);
    const double inverseThreshold = static_cast<double>(scaleQuotient);
    double accumulatedProduct = bindings.energyFloor;
    int significantCount = 0;
    int sampleIndex = 0;

    if (bandWidth >= 4) {
        const std::uint32_t widthBits = static_cast<std::uint32_t>(bandWidth);
        const std::uint32_t blockCount = ((widthBits - 4u) >> 2) + 1u;
        const std::uint32_t groupedCount = blockCount * 4u;

        for (std::uint32_t block = 0; block < blockCount; ++block) {
            for (std::uint32_t lane = 0; lane < 4u; ++lane) {
                const float sample = bandValues[block * 4u + lane];
                const float square = multiplyScalar(sample, sample);
                const double normalizedEnergy = multiplyDouble(
                    static_cast<double>(square), inverseThreshold);

                if (normalizedEnergy > bindings.energyFloor) {
                    const double clampedAccumulator = minSecondDouble(
                        bindings.accumulatedCeiling, accumulatedProduct);
                    const double clampedEnergy = minSecondDouble(
                        bindings.termCeiling, normalizedEnergy);
                    accumulatedProduct = multiplyDouble(clampedAccumulator, clampedEnergy);
                    ++significantCount;
                }
            }
        }

        sampleIndex = static_cast<int>(groupedCount);
    }

    while (sampleIndex < bandWidth) {
        const float sample = bandValues[sampleIndex];
        const float square = multiplyScalar(sample, sample);
        const double normalizedEnergy = multiplyDouble(
            static_cast<double>(square), inverseThreshold);

        if (normalizedEnergy > bindings.energyFloor) {
            const double clampedAccumulator = minSecondDouble(
                bindings.accumulatedCeiling, accumulatedProduct);
            const double clampedEnergy = minSecondDouble(
                bindings.termCeiling, normalizedEnergy);
            accumulatedProduct = multiplyDouble(clampedAccumulator, clampedEnergy);
            ++significantCount;
        }

        ++sampleIndex;
    }

    const float magnitude = static_cast<float>(accumulatedProduct);
    const float decibels = ApproximatePowerDb(&magnitude);
    const float scaledDecibels = multiplyScalar(
        decibels, bindings.scoreScale);
    *outMeasure = addScalar(
        scaledDecibels, static_cast<float>(significantCount));
    return nullptr;
}

void PopulateSfbWindowSegment(
    int* windowCount,
    float* window,
    const SfbWindowKernelBindings& bindings)
{
    const std::int32_t initialCount = *windowCount;
    const std::uint32_t initialCountBits = static_cast<std::uint32_t>(initialCount);
    const std::int32_t doubledInitialCount = signedFromBits(initialCountBits + initialCountBits);

    const float initialCountFloat = static_cast<float>(initialCount);
    const float doubledCountFloat = addScalar(initialCountFloat, initialCountFloat);
    const float denominator = subtractScalar(
        doubledCountFloat, floatFromBits(bindings.denominatorOffsetBits));
    const float step = divideScalar(
        floatFromBits(bindings.stepNumeratorBits), denominator);

    if (initialCount < doubledInitialCount) {
        const float doubledStep = addScalar(step, step);
        const float widthFactor = floatFromBits(bindings.widthFactorBits);
        const float windowBase = floatFromBits(bindings.windowBaseBits);
        const float windowScale = floatFromBits(bindings.windowScaleBits);

        for (std::uint32_t indexBits = initialCountBits;
             signedFromBits(indexBits) < signedFromBits(
                 static_cast<std::uint32_t>(*windowCount) +
                 static_cast<std::uint32_t>(*windowCount));
             ++indexBits) {
            const std::int32_t index = signedFromBits(indexBits);
            const float firstArgument = multiplyScalar(static_cast<float>(index), step);
            const double firstValue = bindings.scalarTransform(
                static_cast<double>(firstArgument));
            const float secondArgument = multiplyScalar(static_cast<float>(index), doubledStep);
            const double secondValue = bindings.scalarTransform(
                static_cast<double>(secondArgument));
            const float firstTerm = subtractScalar(
                windowBase,
                multiplyScalar(static_cast<float>(firstValue), widthFactor));
            const float secondTerm = multiplyScalar(
                static_cast<float>(secondValue), windowScale);
            const std::int32_t currentCount = *windowCount;
            const std::int32_t windowIndex = signedFromBits(
                indexBits - static_cast<std::uint32_t>(currentCount));
            window[windowIndex] = addScalar(firstTerm, secondTerm);
        }
    }
}

void AccumulateLaneBlockMetric(
    const float* samples,
    const float* reference,
    int sampleCount,
    float* result,
    const LaneBlockMetricTableBindings& tables)
{
    const float levelFloor = floatFromBits(tables.levelFloorBits);
    const float levelCeiling = floatFromBits(tables.levelCeilingBits);
    const float scoreScale = floatFromBits(tables.scoreScaleBits);
    const float sampleScale = divideScalar(static_cast<float>(sampleCount), reference[0]);
    std::uint32_t blocksRemaining = arithmeticShiftRight2(sampleCount);
    float laneLevel[4] = {levelFloor, levelFloor, levelFloor, levelFloor};
    std::uint32_t laneHits[4] = {0, 0, 0, 0};

    if (blocksRemaining != 0) {
        const float* block = samples;
        do {
            for (int lane = 0; lane < 4; ++lane) {
                const float sample = block[lane];
                const float square = multiplyScalar(sample, sample);
                const float energy = multiplyScalar(square, sampleScale);
                if (energy > levelFloor)
                    ++laneHits[lane];

                const float raised = maxSecond(levelFloor, energy);
                const float limited = minSecond(levelCeiling, laneLevel[lane]);
                laneLevel[lane] = multiplyScalar(raised, limited);
            }

            block += 4;
            --blocksRemaining;
        } while (blocksRemaining != 0);
    }

    const float firstPair = multiplyScalar(laneLevel[0], laneLevel[1]);
    const float firstTriple = multiplyScalar(firstPair, laneLevel[2]);
    const float laneProduct = multiplyScalar(firstTriple, laneLevel[3]);
    const std::uint32_t hitBits = laneHits[0] + laneHits[1] + laneHits[2] + laneHits[3];
    const std::int32_t totalHits = signedFromBits(hitBits);
    const float decibels = ApproximatePowerDb(&laneProduct);
    const float scaledDecibels = multiplyScalar(decibels, scoreScale);
    *result = addScalar(scaledDecibels, static_cast<float>(totalHits));
}

void AccumulateLaneBlockMetric(
    const float* samples,
    const float* reference,
    int sampleCount,
    float* result)
{
    AccumulateLaneBlockMetric(samples, reference, sampleCount, result,
                              NativeLaneBlockMetricTables());
}

int IsNaNBits(double candidate)
{
    static_assert(sizeof(candidate) == 8);
    const auto* bytes = reinterpret_cast<const unsigned char*>(&candidate);
    std::uint64_t bits = 0;
    for (unsigned int index = 0; index < 8; ++index)
        bits |= static_cast<std::uint64_t>(bytes[index]) << (8u * index);

    return (bits & 0x7FFFFFFFFFFFFFFFULL) > 0x7FF0000000000000ULL ? 1 : 0;
}

int AccumulateLimitedEnergyScore(
    const float* samples,
    const float* scaleDivisor,
    int sampleCount,
    float* score,
    const LimitedEnergyScoreBindings& bindings)
{
    const float guardValue = bindings.guardValue;
    const float scoreScale = bindings.scoreScale;
    const double energyLimit = bindings.energyLimit;
    const double accumulatedLimit = bindings.accumulatedLimit;
    const double threshold = bindings.threshold;

    float deviation;
    AccumulateLaneBlockMetric(
        samples, scaleDivisor, sampleCount, &deviation, bindings.laneMetric);

    if (deviation != guardValue && IsNaNBits(static_cast<double>(deviation)) == 0) {
        *score = deviation;
        return 0;
    }

    const double energyScale = static_cast<double>(
        divideScalar(static_cast<float>(sampleCount), *scaleDivisor));
    double accumulated = threshold;
    int limitedCount = 0;

    for (int sampleIndex = 0; sampleIndex < sampleCount; ++sampleIndex) {
        const float sample = samples[sampleIndex];
        const float square = multiplyScalar(sample, sample);
        const double energy = multiplyDouble(static_cast<double>(square), energyScale);

        if (threshold < energy) {
            const double limitedAccumulated = accumulated < accumulatedLimit
                ? accumulated : accumulatedLimit;
            const double limitedEnergy = energy < energyLimit ? energy : energyLimit;
            accumulated = multiplyDouble(limitedAccumulated, limitedEnergy);
            ++limitedCount;
        }
    }

    const float magnitude = static_cast<float>(accumulated);
    const float decibels = ApproximatePowerDb(&magnitude);
    const float scaledDecibels = multiplyScalar(decibels, scoreScale);
    *score = addScalar(scaledDecibels, static_cast<float>(limitedCount));
    return 0;
}

}  // namespace catb::aac::recovered
