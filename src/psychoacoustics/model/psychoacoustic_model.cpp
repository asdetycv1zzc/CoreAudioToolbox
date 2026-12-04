#include "psychoacoustic_model.h"

#include "backend_six_runtime.h"
#include "pam_arithmetic.h"
#include "pam_scale_control.h"
#include "psychoacoustic_parameters.h"
#include "psychoacoustic_storage.h"
#include "detail/portable_numeric.h"

// #include <immintrin.h>  // Retained CPU-specific dependency.

#include <cfloat>
#include <cstddef>
#include <cstdint>
#include <cstring>

namespace catb::aac::recovered {
namespace {

#if 0  // Retained original SSE/SSE2 scalar helpers and conversions.
double addFloat64(double first, double second) noexcept
{ return _mm_cvtsd_f64(_mm_add_sd(_mm_set_sd(first), _mm_set_sd(second))); }
float orderedMinimumSecondOnEqual(float first, float second) noexcept
{ return _mm_cvtss_f32(_mm_min_ss(_mm_set_ss(first), _mm_set_ss(second))); }
float orderedMaximumSecondOnEqual(float first, float second) noexcept
{ return _mm_cvtss_f32(_mm_max_ss(_mm_set_ss(first), _mm_set_ss(second))); }
float multiplyFloat32(float first, float second) noexcept
{ return _mm_cvtss_f32(_mm_mul_ss(_mm_set_ss(first), _mm_set_ss(second))); }
float subtractFloat32(float first, float second) noexcept
{ return _mm_cvtss_f32(_mm_sub_ss(_mm_set_ss(first), _mm_set_ss(second))); }
float divideFloat32(float first, float second) noexcept
{ return _mm_cvtss_f32(_mm_div_ss(_mm_set_ss(first), _mm_set_ss(second))); }
// CVTTSS2SI and CVTSI2SS in ConvertPsychoacousticFloatToEncodedWord:
// _mm_cvttss_si32(_mm_set_ss(value));
// _mm_cvtss_f32(_mm_cvtsi32_ss(_mm_setzero_ps(), exponent - 0x7f));
#endif

float floatFromBits(std::uint32_t bits) noexcept
{
    float value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

std::uint32_t bitsFromFloat(float value) noexcept
{
    std::uint32_t bits;
    std::memcpy(&bits, &value, sizeof(bits));
    return bits;
}

float addFloat32(float first, float second) noexcept
{
#if FLT_EVAL_METHOD == 0
    return first + second;
#else
    volatile float result = first + second;
    return result;
#endif
}

double addFloat64(double first, double second) noexcept
{
    return detail::AddFloat64(first, second);
}

// Native mode-one backend 6: 18D1F0. Four eight-lane float accumulators
// fold as (a+c)+(b+d); only then are corresponding halves widened to double.
// The C export flattened both folds; the ASM preserves these pairings.
void accumulateBackendSixSumBlock(const float*& source, std::uint32_t count,
                                  double (&totals)[4]) noexcept
{
    const auto addLane = [](const float first, const float second) noexcept {
#if FLT_EVAL_METHOD == 0
        return first + second;
#else
        return addFloat32(first, second);
#endif
    };
    const auto addTotal = [](const double first, const double second) noexcept {
#if FLT_EVAL_METHOD == 0
        return first + second;
#else
        return addFloat64(first, second);
#endif
    };
    float accumulators[4][8]{};
    const std::uint32_t grouped = count & ~31u;
    for (std::uint32_t index = 0; index < grouped; index += 32u) {
        for (std::uint32_t plane = 0; plane < 4; ++plane) {
            for (std::uint32_t lane = 0; lane < 8; ++lane) {
                accumulators[plane][lane] = addLane(
                    accumulators[plane][lane], source[index + plane * 8 + lane]);
            }
        }
    }
    source += grouped;
    float first[8], second[8], combined[8];
    for (std::uint32_t lane = 0; lane < 8; ++lane) {
        first[lane] = addLane(accumulators[0][lane], accumulators[2][lane]);
        second[lane] = addLane(accumulators[1][lane], accumulators[3][lane]);
    }
    if ((count & 16u) != 0) {
        for (std::uint32_t lane = 0; lane < 8; ++lane) {
            first[lane] = addLane(first[lane], source[lane]);
            second[lane] = addLane(second[lane], source[lane + 8]);
        }
        source += 16;
    }
    for (std::uint32_t lane = 0; lane < 8; ++lane)
        combined[lane] = addLane(first[lane], second[lane]);
    constexpr std::uint32_t tailWidths[4] = {8u, 4u, 2u, 1u};
    for (const std::uint32_t width : tailWidths) {
        if ((count & width) != 0) {
            float tail[8]{};
            for (std::uint32_t lane = 0; lane < width; ++lane)
                tail[lane] = source[lane];
            for (std::uint32_t lane = 0; lane < 8; ++lane)
                combined[lane] = addLane(combined[lane], tail[lane]);
            source += width;
        }
    }
    for (std::uint32_t lane = 0; lane < 4; ++lane) {
        totals[lane] = addTotal(totals[lane], addTotal(
            static_cast<double>(combined[lane]),
            static_cast<double>(combined[lane + 4])));
    }
}

float sumBackendSixModeOne(const float* source, std::uint32_t count) noexcept
{
    const std::uintptr_t address = reinterpret_cast<std::uintptr_t>(source);
    if ((address & 3u) != 0) {
        double total = 0.0;
        for (std::uint32_t index = 0; index < count; ++index)
            total = addFloat64(total, static_cast<double>(source[index]));
        return static_cast<float>(total);
    }
    double totals[4]{};
    if ((address & 31u) != 0) {
        std::uint32_t prefix = 8u - static_cast<std::uint32_t>((address & 31u) >> 2);
        if (prefix > count)
            prefix = count;
        float prefixSum = 0.0f;
        for (std::uint32_t index = 0; index < prefix; ++index) {
#if FLT_EVAL_METHOD == 0
            prefixSum = prefixSum + source[index];
#else
            prefixSum = addFloat32(prefixSum, source[index]);
#endif
        }
        totals[0] = static_cast<double>(prefixSum);
        source += prefix;
        count -= prefix;
    }
    while (count >= 8192u) {
        accumulateBackendSixSumBlock(source, 8192u, totals);
        count -= 8192u;
    }
    accumulateBackendSixSumBlock(source, count, totals);
    // The four-byte-aligned branch ends with VHADDPD, then adds its halves.
#if FLT_EVAL_METHOD == 0
    const double first = totals[0] + totals[1];
    const double second = totals[2] + totals[3];
    return static_cast<float>(first + second);
#else
    return static_cast<float>(addFloat64(addFloat64(totals[0], totals[1]),
                                        addFloat64(totals[2], totals[3])));
#endif
}

constexpr std::uint32_t kEncodedFloatWords[64] = {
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
static_assert(sizeof(kEncodedFloatWords) / sizeof(kEncodedFloatWords[0]) == 64);

float foldLanes32(const float lanes[32]) noexcept
{
    // 01E438..01E466 and 01E5F1..01E619 reduce eight packed accumulators
    // pairwise, then add the two horizontal pairs. The C export flattened them.
    float reduced[4];
    for (std::uint32_t lane = 0; lane < 4; ++lane) {
        const float first = addFloat32(lanes[lane], lanes[lane + 4]);
        const float second = addFloat32(lanes[lane + 8], lanes[lane + 12]);
        const float third = addFloat32(lanes[lane + 16], lanes[lane + 20]);
        const float fourth = addFloat32(lanes[lane + 24], lanes[lane + 28]);
        reduced[lane] = addFloat32(addFloat32(first, second),
                                   addFloat32(third, fourth));
    }
    return addFloat32(addFloat32(reduced[0], reduced[2]),
                       addFloat32(reduced[1], reduced[3]));
}

void accumulate1024Chunk(const float* values, float& sum) noexcept
{
    constexpr std::uint32_t kSamples = 1024;
    const std::uintptr_t address = reinterpret_cast<std::uintptr_t>(values);
    if ((address & 3u) != 0u) {
        for (std::uint32_t index = 0; index < kSamples; ++index)
            sum = addFloat32(sum, values[index]);
        return;
    }

    const std::uint32_t alignment = static_cast<std::uint32_t>(address & 15u);
    const std::uint32_t prefix = alignment == 0u ? 0u : (16u - alignment) >> 2;
    for (std::uint32_t index = 0; index < prefix; ++index)
        sum = addFloat32(sum, values[index]);

    const std::uint32_t laneEnd =
        kSamples - ((0u - prefix) & 31u);
    float lanes[32]{};
    lanes[0] = sum;
    for (std::uint32_t offset = prefix; offset < laneEnd; offset += 32u) {
        for (std::uint32_t lane = 0; lane < 32u; ++lane)
            lanes[lane] = addFloat32(lanes[lane], values[offset + lane]);
    }
    sum = foldLanes32(lanes);

    const std::uint32_t tailCount = kSamples - laneEnd;
    const std::uint32_t groupedTail = tailCount & ~3u;
    if (groupedTail != 0u) {
        float tailLanes[4] = {sum, 0.0f, 0.0f, 0.0f};
        for (std::uint32_t offset = 0; offset < groupedTail; offset += 4u) {
            tailLanes[0] = addFloat32(tailLanes[0], values[laneEnd + offset]);
            tailLanes[1] = addFloat32(tailLanes[1], values[laneEnd + offset + 1u]);
            tailLanes[2] = addFloat32(tailLanes[2], values[laneEnd + offset + 2u]);
            tailLanes[3] = addFloat32(tailLanes[3], values[laneEnd + offset + 3u]);
        }
        sum = addFloat32(addFloat32(tailLanes[0], tailLanes[2]),
                           addFloat32(tailLanes[1], tailLanes[3]));
    }
    for (std::uint32_t index = groupedTail; index < tailCount; ++index)
        sum = addFloat32(sum, values[laneEnd + index]);
}

float accumulateRemainder(const float* values, std::uint32_t count) noexcept
{
    float sum = 0.0f;
    if (count < 32u) {
        for (std::uint32_t index = 0; index < count; ++index)
            sum = addFloat32(sum, values[index]);
        return sum;
    }

    const std::uintptr_t address = reinterpret_cast<std::uintptr_t>(values);
    if ((address & 3u) != 0u) {
        for (std::uint32_t index = 0; index < count; ++index)
            sum = addFloat32(sum, values[index]);
        return sum;
    }

    const std::uint32_t alignment = static_cast<std::uint32_t>(address & 15u);
    const std::uint32_t prefix = alignment == 0u ? 0u : (16u - alignment) >> 2;
    if (count < prefix + 32u) {
        for (std::uint32_t index = 0; index < count; ++index)
            sum = addFloat32(sum, values[index]);
        return sum;
    }

    for (std::uint32_t index = 0; index < prefix; ++index)
        sum = addFloat32(sum, values[index]);
    const std::uint32_t laneEnd = count - ((count - prefix) & 31u);
    float lanes[32]{};
    lanes[0] = sum;
    for (std::uint32_t offset = prefix; offset < laneEnd; offset += 32u) {
        for (std::uint32_t lane = 0; lane < 32u; ++lane)
            lanes[lane] = addFloat32(lanes[lane], values[offset + lane]);
    }
    sum = foldLanes32(lanes);

    const std::uint32_t tailCount = count - laneEnd;
    const std::uint32_t groupedTail = tailCount & ~3u;
    if (groupedTail != 0u) {
        float tailLanes[4] = {sum, 0.0f, 0.0f, 0.0f};
        for (std::uint32_t offset = 0; offset < groupedTail; offset += 4u) {
            tailLanes[0] = addFloat32(tailLanes[0], values[laneEnd + offset]);
            tailLanes[1] = addFloat32(tailLanes[1], values[laneEnd + offset + 1u]);
            tailLanes[2] = addFloat32(tailLanes[2], values[laneEnd + offset + 2u]);
            tailLanes[3] = addFloat32(tailLanes[3], values[laneEnd + offset + 3u]);
        }
        sum = addFloat32(addFloat32(tailLanes[0], tailLanes[2]),
                           addFloat32(tailLanes[1], tailLanes[3]));
    }
    for (std::uint32_t index = groupedTail; index < tailCount; ++index)
        sum = addFloat32(sum, values[laneEnd + index]);
    return sum;
}

template <typename T>
T loadAt(const void* base, std::size_t offset) noexcept
{
    T value;
    std::memcpy(&value, static_cast<const unsigned char*>(base) + offset,
                sizeof(value));
    return value;
}

template <typename T>
void storeAt(void* base, std::size_t offset, T value) noexcept
{
    std::memcpy(static_cast<unsigned char*>(base) + offset, &value,
                sizeof(value));
}

void subtractFloatBuffers(const float* first, const float* second,
                         float* destination, std::int32_t count) noexcept
{
    for (std::int32_t index = 0; index < count; ++index)
        destination[index] = first[index] - second[index];
}

void sumBoundedSegments(const float* source, const std::int32_t* boundaries,
                        std::int32_t segmentCount, float* destination) noexcept
{
    std::int32_t begin = boundaries[0];
    for (std::int32_t segment = 0; segment < segmentCount; ++segment) {
        const std::int32_t end = boundaries[segment + 1];
        (void)SumPsychoacousticFloatRange(
            source + begin, static_cast<std::uint32_t>(end - begin),
            destination + segment);
        begin = end;
    }
}

std::int32_t divideSignedByEight(std::int32_t value) noexcept
{
    return (value + ((value >> 31) & 7)) >> 3;
}

float orderedMinimumSecondOnEqual(float first, float second) noexcept
{
    return detail::MinFloat32SecondOnTie(first, second);
}

float orderedMaximumSecondOnEqual(float first, float second) noexcept
{
    return detail::MaxFloat32SecondOnTie(first, second);
}

const float* getHistoryRow(void* history, std::uint32_t index) noexcept
{
    if (loadAt<std::uint32_t>(history, 4) <= index)
        return nullptr;
    const auto rows = loadAt<const float* const*>(history, 0x18);
    return rows[index];
}

float multiplyFloat32(float first, float second) noexcept
{
#if FLT_EVAL_METHOD == 0
    return first * second;
#else
    return detail::MultiplyFloat32(first, second);
#endif
}

float subtractFloat32(float first, float second) noexcept
{
#if FLT_EVAL_METHOD == 0
    return first - second;
#else
    return detail::SubtractFloat32(first, second);
#endif
}

float divideFloat32(float first, float second) noexcept
{
#if FLT_EVAL_METHOD == 0
    return first / second;
#else
    return detail::DivideFloat32(first, second);
#endif
}

std::uint32_t modelWord(const PsychoacousticModelStaticData& data,
                        std::uint64_t address) noexcept
{
    switch (address) {
    case 0x18063c6d4ULL: return data.word_18063c6d4;
    case 0x18063c798ULL: return data.word_18063c798;
    case 0x18063c79cULL: return data.word_18063c79c;
    case 0x18063c7a0ULL: return data.word_18063c7a0;
    case 0x18063c7a4ULL: return data.word_18063c7a4;
    case 0x18063c7a8ULL: return data.word_18063c7a8;
    case 0x18063c7acULL: return data.word_18063c7ac;
    case 0x18063c7b0ULL: return data.words_18063c7b0_to_18063c7cc[0];
    case 0x18063c7b4ULL: return data.words_18063c7b0_to_18063c7cc[1];
    case 0x18063c7b8ULL: return data.words_18063c7b0_to_18063c7cc[2];
    case 0x18063c7bcULL: return data.words_18063c7b0_to_18063c7cc[3];
    case 0x18063c7c0ULL: return data.words_18063c7b0_to_18063c7cc[4];
    case 0x18063c7c4ULL: return data.words_18063c7b0_to_18063c7cc[5];
    case 0x18063c7c8ULL: return data.words_18063c7b0_to_18063c7cc[6];
    case 0x18063c7ccULL: return data.words_18063c7b0_to_18063c7cc[7];
    case 0x18063b7dcULL: return data.word_18063b7dc;
    case 0x18063b73cULL: return data.word_18063b73c;
    case 0x180635b7cULL: return data.word_180635b7c;
    case 0x1806374c8ULL: return data.word_1806374c8;
    case 0x180636920ULL: return data.word_180636920;
    case 0x18063aed8ULL: return data.word_18063aed8;
    case 0x18063aeb4ULL: return data.word_18063aeb4;
    case 0x1806372a8ULL: return data.word_1806372a8;
    case 0x1806372b0ULL: return data.word_1806372b0;
    case 0x180636948ULL: return data.word_180636948;
    default: return 0;
    }
}

void runTwoSidedEnvelope(std::int32_t count, const float* forwardWeights,
                         const float* backwardWeights, const float* source,
                         float increment, float* output) noexcept
{
    output[0] = source[0];
    float state = 0.0f;
    for (std::int32_t index = 1; index < count; ++index) {
        const float squaredState = multiplyFloat32(state, state);
        const float candidate = subtractFloat32(
            addFloat32(output[index - 1], forwardWeights[index - 1]),
            squaredState);
        if (candidate <= source[index]) {
            state = 0.0f;
            output[index] = source[index];
        } else {
            state = addFloat32(state, increment);
            output[index] = candidate;
        }
    }
    for (std::int32_t index = count - 2; index >= 0; --index) {
        const float candidate = subtractFloat32(output[index + 1],
                                                 backwardWeights[index]);
        if (candidate > output[index])
            output[index] = candidate;
    }
}

void combineModelBuffers(std::uint32_t count, const float* secondBase,
                         const float* thirdBase, float* fourthInOut,
                         float* fifthInOut, float* sixthOut,
                         float* seventhOut) noexcept
{
    for (std::uint32_t index = 0; index < count; ++index) {
        const float delta = subtractFloat32(fourthInOut[index], thirdBase[index]);
        sixthOut[index] = delta;
        fifthInOut[index] = subtractFloat32(fifthInOut[index], thirdBase[index]);
        seventhOut[index] = addFloat32(secondBase[index], sixthOut[index]);
    }
}

void buildPrefixWeightedRanges(const float* source, std::int32_t count,
                               const float* d8, const float* e0,
                               const std::int32_t* boundaryIndices,
                               float* destination) noexcept
{
    float prefix[kPamPartitionCountLimit + 1]{};
    float weighted[kPamPartitionCountLimit + 2]{};
    float prefixAccumulator = 0.0f;
    float weightedAccumulator = 0.0f;
    for (std::int32_t index = 0; index < count; ++index) {
        prefixAccumulator = addFloat32(prefixAccumulator, source[index]);
        prefix[index + 1] = prefixAccumulator;
        const std::int32_t reverseIndex = count - index - 1;
        weightedAccumulator = addFloat32(
            weightedAccumulator, source[reverseIndex]);
        weightedAccumulator = multiplyFloat32(
            weightedAccumulator, e0[reverseIndex]);
        weighted[reverseIndex + 2] = weightedAccumulator;
        prefixAccumulator = multiplyFloat32(prefixAccumulator, d8[index]);
    }

    for (std::int32_t outputIndex = 0; outputIndex < count; ++outputIndex) {
        const std::int32_t start = boundaryIndices[outputIndex] + 1;
        float value = prefix[start];
        if (outputIndex < count - 1)
            value = addFloat32(value, weighted[outputIndex + 3]);
        for (std::int32_t index = start; index <= outputIndex; ++index)
            value = addFloat32(value, source[index]);
        destination[outputIndex] = value;
    }
}

void buildPeakRegions(std::int32_t outputCount, std::int32_t sampleCount,
                      const float* first, const float* second,
                      float* differences, float* peakValues,
                      float threshold) noexcept
{
    for (std::int32_t index = 0; index < outputCount; ++index)
        peakValues[index] = 0.0f;

    float peak = 0.0f;
    std::int32_t runLength = 0;
    std::int32_t runStart = 0;
    bool positiveRun = false;
    for (std::int32_t index = 0; index < sampleCount; ++index) {
        const float difference = first[index] - second[index];
        differences[index] = difference;

        float peakValue = peak;
        bool nextPositive = positiveRun;
        if (positiveRun) {
            if (0.0f > difference)
                nextPositive = false;
        } else if (threshold < difference) {
            runLength = 0;
            peak = 0.0f;
            runStart = index;
            nextPositive = true;
            peakValue = difference;
            if (difference <= peak)
                peakValue = peak;
        }
        if (positiveRun && nextPositive) {
            peakValue = difference;
            if (difference <= peak)
                peakValue = peak;
        }

        std::int32_t nextLength = runLength + 1;
        if (!nextPositive)
            nextLength = runLength;
        if ((positiveRun && !nextPositive) ||
            (index == sampleCount - 1 && nextPositive))
            peakValues[nextLength / 2 + runStart] = peakValue;
        runLength = nextLength;
        peak = peakValue;
        positiveRun = nextPositive;
    }
}

void buildSmoothedEnvelope(const float* backwardWeights,
                           const float* forwardWeights,
                           const float* source, std::int32_t count,
                           float transitionScale, float* envelope,
                           float* normalized) noexcept
{
    if (count <= 0)
        return;
    envelope[count - 1] = source[count - 1];
    for (std::int32_t index = count - 2; index >= 0; --index) {
        const float decrement = multiplyFloat32(
            backwardWeights[index], transitionScale);
        const float candidate = subtractFloat32(envelope[index + 1], decrement);
        const float floor = source[index];
        envelope[index] = candidate <= floor ? floor : candidate;
    }
    for (std::int32_t index = 1; index < count; ++index) {
        const float increment = multiplyFloat32(
            forwardWeights[index - 1], transitionScale);
        const float candidate = addFloat32(increment, envelope[index - 1]);
        if (candidate > envelope[index])
            envelope[index] = candidate;
    }
    for (std::int32_t index = 0; index < count; ++index) {
        const float value = envelope[index];
        normalized[index] = value <= 0.0f ? 0.0f :
            divideFloat32(source[index], value);
    }
}

void applyExcursionLimit(std::int32_t activeCount, std::int32_t outputCount,
                         const float* factors, const float* limits,
                         const float* source, float scale, float offset,
                         float cap, float* destination) noexcept
{
    std::int32_t index = 0;
    for (; index < activeCount; ++index) {
        const float input = source[index];
        destination[index] = input;
        float excess = input - (offset + limits[index]);
        if (excess > 0.0f) {
            excess = (excess * scale) * factors[index];
            if (cap <= excess)
                excess = cap;
            destination[index] = input - excess;
        }
    }
    for (; index < outputCount; ++index)
        destination[index] = source[index];
}

void subtractStrided(const float* first, std::int32_t firstStride,
                     const float* second, std::int32_t secondStride,
                     float* destination, std::int32_t destinationStride,
                     std::int32_t count) noexcept
{
    // 3FC590 dispatches all-unit strides through 002320/01DB80, whose
    // subtraction order is second-first. Its non-unit loop is first-second.
    if (firstStride == 1 && secondStride == 1 && destinationStride == 1) {
        (void)SubtractPamFloatBuffersSelectorZero(first, second, destination, count);
        return;
    }
    for (std::int32_t index = 0; index < count; ++index)
        destination[index * destinationStride] =
            first[index * firstStride] - second[index * secondStride];
}

void prepareModelScratch(void* parameters, void* blockState,
                         std::uint8_t rowPath) noexcept
{
    const auto* const source = loadAt<const float*>(blockState, 0);
    const auto* const partitionBounds = loadAt<const std::int32_t*>(parameters, 0);
    const std::int32_t partitionCount = loadAt<std::int32_t>(parameters, 0x28);
    auto* const partitionSums = loadAt<float*>(blockState, 0x18);
    sumBoundedSegments(source, partitionBounds, partitionCount, partitionSums);
    (void)AddPamFloatConstantSelectorZero(
        partitionSums, floatFromBits(0x3f800000u), partitionSums,
        partitionCount);

    const auto* const longBounds = loadAt<const std::int32_t*>(parameters, 0x18);
    const std::int32_t longCount = loadAt<std::int32_t>(parameters, 0x2c);
    auto* const longSums = loadAt<float*>(blockState, 0x38);
    sumBoundedSegments(source, longBounds, longCount, longSums);

    if (rowPath == 0)
        return;

    const auto* const shortBounds = loadAt<const std::int32_t*>(parameters, 0x20);
    const std::int32_t shortCount = loadAt<std::int32_t>(parameters, 0x30);
    float shortSums[16]{};
    sumBoundedSegments(source, shortBounds, shortCount, shortSums);
    (void)AddPamFloatConstantSelectorZero(
        shortSums, floatFromBits(0x3f800000u), shortSums, shortCount);

    auto* const workspace = loadAt<void*>(parameters, 0x1b8);
    auto* const shortScale = loadAt<float*>(parameters, 0x70);
    auto* const shortSeed = static_cast<float*>(
        loadAt<void*>(workspace, 14u * sizeof(void*)));
    ComputePamScaleSeedLogarithms(shortSums, shortSeed, shortCount);
    (void)SubtractPamFloatBuffersSelectorZero(
        shortScale, shortSeed, shortSeed, shortCount);

    auto* const shortSourceRows = loadAt<float**>(blockState, 0x08);
    auto* const rowScratch = loadAt<float**>(blockState, 0x40);
    auto* const rowBias = loadAt<float*>(parameters, 0x68);
    for (std::int32_t row = 0; row < 8; ++row) {
        float* const rowValues = rowScratch[row];
        const float* const rowSource = shortSourceRows[row];
        std::int32_t cursor = shortBounds[0];
        for (std::int32_t band = 0; band < shortCount; ++band) {
            const std::int32_t end = divideSignedByEight(shortBounds[band + 1]);
            (void)SumPsychoacousticFloatRange(
                rowSource + cursor, static_cast<std::uint32_t>(end - cursor),
                rowValues + band);
            cursor = end;
        }
        auto* const rowSeed = static_cast<float*>(loadAt<void*>(workspace,
            static_cast<std::size_t>(row + 1) * sizeof(void*)));
        ComputePamScaleSeedLogarithms(rowValues, rowSeed, shortCount);
        (void)SubtractPamFloatBuffersSelectorZero(
            rowBias, rowSeed, rowSeed, shortCount);
    }
}

void runHistoryFilter(void* history, std::uint32_t firstOffsetBits,
                      std::uint32_t secondOffsetBits,
                      std::uint32_t thirdOffsetBits, std::int32_t count,
                      float* destination) noexcept
{
    const float* const rows[3] = {
        getHistoryRow(history, 0), getHistoryRow(history, 1),
        getHistoryRow(history, 2)};
    const float firstOffset = floatFromBits(firstOffsetBits);
    const float secondOffset = floatFromBits(secondOffsetBits);
    const float thirdOffset = floatFromBits(thirdOffsetBits);
    for (std::int32_t index = 0; index < count; ++index) {
        float value = addFloat32(rows[1][index], firstOffset);
        value = orderedMinimumSecondOnEqual(value, rows[0][index]);
        const float next = addFloat32(rows[2][index], secondOffset);
        value = orderedMinimumSecondOnEqual(next, value);
        const float last = addFloat32(rows[0][index], thirdOffset);
        destination[index] = orderedMaximumSecondOnEqual(last, value);
    }
}
}  // namespace

const std::uint32_t* NativePsychoacousticEncodedFloatWords() noexcept
{
    return kEncodedFloatWords;
}

std::size_t NativePsychoacousticEncodedFloatWordCount() noexcept
{
    return sizeof(kEncodedFloatWords) / sizeof(kEncodedFloatWords[0]);
}

const PsychoacousticModelStaticData& GetNativePsychoacousticModelStaticData() noexcept
{
    static const PsychoacousticModelStaticData data = {
        kEncodedFloatWords,
        sizeof(kEncodedFloatWords) / sizeof(kEncodedFloatWords[0]),
        0x41c00000u,
        0x42700000u,
        0xc0000000u,
        0xc1f00000u,
        0x3d4ccccdu,
        0x3b23d70au,
        0x3f800000u,
        0x3f666666u,
        0x3f000000u,
        0x42c80000u,
        0x40000000u,
        0x461c4000u,
        0x40e00000u,
        0x41400000u,
        {0x41507ae1u, 0x41507ae1u, 0x41507ae1u, 0x41507ae1u,
         0x41707ae1u, 0x41707ae1u, 0x41707ae1u, 0x41707ae1u},
        0x40c00000u,
        0x41700000u,
        0x3eaa152du,
        0x42800000u,
        0x42fe0000u,
        0x447a0000u};
    return data;
}

std::int32_t SumPsychoacousticFloatRangeSelectorZero(
    const float* values, std::uint32_t count, float* output) noexcept
{
    if (values == nullptr || output == nullptr)
        return -8;
    const auto signedCount = static_cast<std::int32_t>(count);
    if (signedCount < 1)
        return -6;

    double total = 0.0;
    const std::uint32_t fullChunks = static_cast<std::uint32_t>(signedCount) >> 10;
    for (std::uint32_t chunk = 0; chunk < fullChunks; ++chunk) {
        float chunkSum = 0.0f;
        accumulate1024Chunk(values + static_cast<std::size_t>(chunk) * 1024u,
                            chunkSum);
        total += static_cast<double>(chunkSum);
    }

    const std::uint32_t remainder = static_cast<std::uint32_t>(signedCount) & 0x3ffu;
    if (remainder != 0u) {
        const float remainderSum = accumulateRemainder(
            values + static_cast<std::size_t>(fullChunks) * 1024u, remainder);
        total += static_cast<double>(remainderSum);
    }
    *output = static_cast<float>(total);
    return 0;
}

std::int32_t SumPsychoacousticFloatRange(
    const float* values, std::uint32_t count, float* output) noexcept
{
    const std::int32_t backend = NativeAnalysisBackendSelector();
    if (backend == 0)
        return SumPsychoacousticFloatRangeSelectorZero(values, count, output);
    if (values == nullptr || output == nullptr)
        return -8;
    if (static_cast<std::int32_t>(count) < 1)
        return -6;
    if (backend != 6)
        return -15;
    *output = sumBackendSixModeOne(values, count);
    return 0;
}

std::uint32_t ConvertPsychoacousticFloatToEncodedWord(
    float value, const PsychoacousticModelStaticData& staticData) noexcept
{
    const float scaled = multiplyFloat32(
        value, floatFromBits(staticData.word_18063f600));
    const int exponent = detail::TruncateFloatToInt32(addFloat32(
        scaled, floatFromBits(staticData.word_1806370d8)));
    const float fraction = multiplyFloat32(
        subtractFloat32(scaled, static_cast<float>(exponent - 0x7f)),
        floatFromBits(staticData.word_18063f608));
    const int tableIndex = detail::TruncateFloatToInt32(fraction);
    return staticData.encodedFloatWords[tableIndex] |
           (static_cast<std::uint32_t>(exponent) << 23);
}

void ConvertPsychoacousticFloatArrayToEncodedWords(
    const float* source, std::uint32_t* destination, std::int32_t count,
    const PsychoacousticModelStaticData& staticData) noexcept
{
    for (std::int32_t index = 0; index < count; ++index)
        destination[index] = ConvertPsychoacousticFloatToEncodedWord(
            source[index], staticData);
}

static void EncodePsychoacousticFloatsInPlace(
    float* values, std::int32_t count,
    const PsychoacousticModelStaticData& staticData) noexcept
{
    for (std::int32_t index = 0; index < count; ++index) {
        const std::uint32_t bits = ConvertPsychoacousticFloatToEncodedWord(
            values[index], staticData);
        std::memcpy(values + index, &bits, sizeof(bits));
    }
}

std::uint64_t ComputePsychoacousticBlockValues(
    void* channel, std::int32_t blockType, std::uint64_t unusedNativeN,
    void* parameters, void* blockState, std::int32_t processingMode) noexcept
{
    const PsychoacousticModelStaticData& staticData =
        GetNativePsychoacousticModelStaticData();
    (void)unusedNativeN;

    const auto wrapSigned = [](std::uint32_t bits) noexcept {
        std::int32_t value;
        std::memcpy(&value, &bits, sizeof(value));
        return value;
    };
    const auto addSigned = [&wrapSigned](std::int32_t left,
                                         std::int32_t right) noexcept {
        return wrapSigned(static_cast<std::uint32_t>(left) +
                          static_cast<std::uint32_t>(right));
    };
    const auto subtractSigned = [&wrapSigned](std::int32_t left,
                                              std::int32_t right) noexcept {
        return wrapSigned(static_cast<std::uint32_t>(left) -
                          static_cast<std::uint32_t>(right));
    };
    const auto constant = [&staticData](std::uint64_t address) noexcept {
        return floatFromBits(modelWord(staticData, address));
    };
    const auto toFloat = [](std::int32_t value) noexcept {
        return static_cast<float>(value);
    };
    const auto truncateFloat = [](float value) noexcept {
        return detail::TruncateFloatToInt32(value);
    };
    const auto floatAt = [](const void* base, std::size_t offset) noexcept {
        return loadAt<float*>(base, offset);
    };
    const auto pointerAt = [](const void* base, std::size_t offset) noexcept {
        return loadAt<void*>(base, offset);
    };
#if FLT_EVAL_METHOD == 0
    // Native 403380 keeps these unfused binary32 operations in registers.
    const auto add = [](float left, float right) noexcept { return left + right; };
    const auto subtract = [](float left, float right) noexcept { return left - right; };
    const auto multiply = [](float left, float right) noexcept { return left * right; };
    const auto divide = [](float left, float right) noexcept { return left / right; };
#else
    const auto add = [](float left, float right) noexcept {
        return addFloat32(left, right);
    };
    const auto subtract = [](float left, float right) noexcept {
        return subtractFloat32(left, right);
    };
    const auto multiply = [](float left, float right) noexcept {
        return multiplyFloat32(left, right);
    };
    const auto divide = [](float left, float right) noexcept {
        return divideFloat32(left, right);
    };
#endif
    const auto maximum = [](float left, float right) noexcept {
        return orderedMaximumSecondOnEqual(left, right);
    };
    const auto minimum = [](float left, float right) noexcept {
        return orderedMinimumSecondOnEqual(left, right);
    };
    const auto greater = [](float left, float right) noexcept {
        return left > right;
    };
    const auto loadBits = [](const float* values, std::int32_t index) noexcept {
        return static_cast<std::int32_t>(
            loadAt<std::uint32_t>(values, static_cast<std::size_t>(index) * 4));
    };
    const auto storeBits = [](float* values, std::int32_t index,
                              std::int32_t bits) noexcept {
        storeAt(values, static_cast<std::size_t>(index) * 4,
                static_cast<std::uint32_t>(bits));
    };

    const std::int32_t partitionCount =
        loadAt<std::int32_t>(parameters, 0x28);
    const std::int32_t shortCount = loadAt<std::int32_t>(parameters, 0x30);
    const std::int32_t longCount = loadAt<std::int32_t>(parameters, 0x2c);
    const std::uint16_t initialFlags = loadAt<std::uint16_t>(channel, 0x240);
    const std::uint8_t rowPath =
        static_cast<std::uint8_t>(initialFlags != 0 || blockType == 2);
    void* const workspace = loadAt<void*>(parameters, 0x1b8);

    float* const array00 = floatAt(workspace, 0x00);
    float* const array48 = floatAt(workspace, 0x48);
    float* const array50 = floatAt(workspace, 0x50);
    float* const array58 = floatAt(workspace, 0x58);
    float* const array60 = floatAt(workspace, 0x60);
    float* const array68 = floatAt(workspace, 0x68);
    float* const array70 = floatAt(workspace, 0x70);
    float* const array80 = floatAt(workspace, 0x80);
    float* const array88 = floatAt(workspace, 0x88);
    float* const array90 = floatAt(workspace, 0x90);
    float* const array98 = floatAt(workspace, 0x98);
    float* const arrayA0 = floatAt(workspace, 0xa0);
    float* const arrayA8 = floatAt(workspace, 0xa8);
    float* const arrayB0 = floatAt(workspace, 0xb0);
    float* const arrayB8 = floatAt(workspace, 0xb8);
    float* const arrayC0 = floatAt(workspace, 0xc0);
    float* const arrayC8 = floatAt(workspace, 0xc8);
    float* const source0 = loadAt<float*>(blockState, 0x00);
    float* const source18 = loadAt<float*>(blockState, 0x18);
    float* const output48 = loadAt<float*>(blockState, 0x48);
    float** const outputRows = loadAt<float**>(blockState, 0x50);

    prepareModelScratch(parameters, blockState, rowPath);

    const float* const factorsD0 = loadAt<const float*>(parameters, 0xd0);
    for (std::int32_t index = 0; index < partitionCount; ++index)
        array90[index] = multiply(source18[index], factorsD0[index]);
    ComputePamScaleSeedLogarithms(array90, array90, partitionCount);

    std::int32_t selectedIndex = partitionCount;
    float runningValue = array90[0];
    const float dropConstant = constant(0x18063c7a0ULL);
    float lowerValue = subtract(runningValue, dropConstant);
    const float incrementConstant = constant(0x18063c7a8ULL);
    for (std::int32_t index = 1; index < partitionCount; ++index) {
        runningValue = add(runningValue, incrementConstant);
        const float comparisonValue = maximum(runningValue, lowerValue);
        const float value = array90[index];
        if (greater(value, comparisonValue)) {
            lowerValue = subtract(value, dropConstant);
            runningValue = value;
            selectedIndex = index;
        }
    }

    std::int32_t selectedCount = partitionCount;
    if (selectedIndex > 20) {
        const std::int32_t firstCandidate = addSigned(
            loadAt<std::int32_t>(parameters, 0x164), 1);
        const std::int32_t secondCandidate = addSigned(
            loadAt<std::int32_t>(parameters, 0x168), 1);
        const std::int32_t candidate =
            selectedIndex > firstCandidate ? selectedIndex : firstCandidate;
        selectedCount = candidate > secondCandidate ? candidate : secondCandidate;
        float sum = 0.0f;
        float squareSum = 0.0f;
        for (std::int32_t index = selectedCount - 20;
             index < selectedCount; ++index) {
            const float value = array90[index];
            sum = add(sum, value);
            squareSum = add(squareSum, multiply(value, value));
        }
        const float scaledSquares =
            multiply(squareSum, constant(0x18063b7dcULL));
        const float scaledSum = multiply(sum, constant(0x18063c798ULL));
        const float difference = subtract(scaledSquares, multiply(scaledSum, sum));
        if (difference > constant(0x18063c7a4ULL))
            selectedCount = partitionCount;
    }

    const std::int32_t lastSelected = selectedCount - 1;
    std::int32_t window = loadAt<std::int32_t>(parameters, 0x164);
    float sum = 0.0f;
    for (std::int32_t index = lastSelected; index >= selectedCount - window; --index)
        sum = add(sum, array90[index]);
    const std::int32_t firstRepeated = selectedCount - (window + 1) / 2;
    std::int32_t firstSliding = lastSelected;
    if (lastSelected >= firstRepeated) {
        for (std::int32_t index = lastSelected; index >= firstRepeated; --index)
            arrayA0[index] = sum;
        firstSliding = firstRepeated - 1;
        window = loadAt<std::int32_t>(parameters, 0x164);
    }
    std::int32_t incoming32 = selectedCount - window - 1;
    std::int32_t signedIncoming = incoming32;
    std::int32_t incoming = signedIncoming;
    std::int32_t outgoing = lastSelected;
    for (std::int32_t index = firstSliding; index >= 0; --index) {
        sum = subtract(sum, array90[outgoing]);
        sum = add(sum, array90[incoming]);
        --signedIncoming;
        incoming32 = subtractSigned(incoming32, 1);
        incoming = incoming32 < 0 ? -signedIncoming : signedIncoming;
        arrayA0[index] = sum;
        --outgoing;
    }

    window = loadAt<std::int32_t>(parameters, 0x168);
    const float secondWindowScale = multiply(
        loadAt<float>(parameters, 0x170), loadAt<float>(parameters, 0x16c));
    sum = 0.0f;
    for (std::int32_t index = lastSelected; index >= selectedCount - window; --index)
        sum = add(sum, arrayA0[index]);
    const std::int32_t secondRepeated = selectedCount - (window + 1) / 2;
    firstSliding = lastSelected;
    if (lastSelected >= secondRepeated) {
        for (std::int32_t index = lastSelected; index >= secondRepeated; --index)
            arrayB8[index] = multiply(secondWindowScale, sum);
        firstSliding = secondRepeated - 1;
        window = loadAt<std::int32_t>(parameters, 0x168);
    }
    incoming32 = selectedCount - window - 1;
    signedIncoming = incoming32;
    incoming = signedIncoming;
    outgoing = lastSelected;
    for (std::int32_t index = firstSliding; index >= 0; --index) {
        sum = subtract(sum, arrayA0[outgoing]);
        sum = add(sum, arrayA0[incoming]);
        --signedIncoming;
        incoming32 = subtractSigned(incoming32, 1);
        incoming = incoming32 < 0 ? -signedIncoming : signedIncoming;
        arrayB8[index] = multiply(secondWindowScale, sum);
        --outgoing;
    }

    buildPeakRegions(partitionCount, selectedCount, array90, arrayB8,
                     array98, arrayA0, constant(0x18063c6d4ULL));
    buildSmoothedEnvelope(
        loadAt<const float*>(parameters, 0x100),
        loadAt<const float*>(parameters, 0xf8), arrayA0, partitionCount,
        constant(0x180636920ULL), array98, arrayA8);

    const float initialAverage = arrayA8[0];
    const float outerScale = loadAt<float>(parameters, 0x160);
    float accumulated = initialAverage;
    std::int32_t removeCursor = 0;
    std::int32_t addCursor = 0;
    for (std::int32_t index = 0; index < partitionCount; ++index) {
        const auto* const removeCounts = loadAt<const std::int32_t*>(parameters, 0x88);
        const auto* const addCounts = loadAt<const std::int32_t*>(parameters, 0x90);
        const std::int32_t removeCount = removeCounts[index];
        for (std::int32_t count = 0; count < removeCount; ++count)
            accumulated = subtract(accumulated, arrayA8[removeCursor++]);
        const std::int32_t addCount = addCounts[index];
        for (std::int32_t count = 0; count < addCount; ++count) {
            if (addCursor < partitionCount - 1) {
                ++addCursor;
                accumulated = add(accumulated, arrayA8[addCursor]);
            }
        }
        float value = multiply(accumulated,
            loadAt<const float*>(parameters, 0x98)[index]);
        value = multiply(value, outerScale);
        value = multiply(value, value);
        arrayB0[index] = divide(constant(0x180635b7cULL),
            add(multiply(value, value), constant(0x180635b7cULL)));
    }

    applyExcursionLimit(
        selectedCount, partitionCount, arrayB0, arrayB8, array90,
        loadAt<float>(parameters, 0x158), loadAt<float>(parameters, 0x15c),
        constant(0x18063c79cULL), arrayC8);
    EncodePsychoacousticFloatsInPlace(arrayC8, partitionCount, staticData);
    buildPrefixWeightedRanges(
        arrayC8, partitionCount, loadAt<const float*>(parameters, 0xd8),
        loadAt<const float*>(parameters, 0xe0),
        loadAt<const std::int32_t*>(parameters, 0x108), array00);
    ComputePamScaleSeedLogarithms(array00, arrayC0, partitionCount);
    subtractStrided(loadAt<const float*>(parameters, 0x118), 1, arrayC0, 1,
                    array48, 1, partitionCount);
    runTwoSidedEnvelope(partitionCount,
        loadAt<const float*>(parameters, 0xe8),
        loadAt<const float*>(parameters, 0xf0), array48,
        loadAt<float>(parameters, 0x110), array50);
    combineModelBuffers(static_cast<std::uint32_t>(partitionCount),
        loadAt<const float*>(parameters, 0x58),
        loadAt<const float*>(parameters, 0xc8), array50, arrayC8,
        array58, array60);
    ComputePamScaleSeedLogarithms(source18, array68, partitionCount);
    subtractFloatBuffers(array68, array58, array68, partitionCount);

    if (0.0f < loadAt<float>(parameters, 0x130)) {
        const std::int32_t rampBegin = truncateFloat(
            toFloat(selectedCount) * constant(0x1806374c8ULL));
        const std::int32_t remaining = selectedCount - rampBegin;
        const float denominator = maximum(toFloat(remaining), constant(0x180635b7cULL));
        const float rampStep = divide(loadAt<float>(parameters, 0x130), denominator);
        std::int32_t rampIndex = 1;
        for (std::int32_t index = rampBegin; index < selectedCount; ++index) {
            if (array68[index] < 0.0f) {
                const float amount = minimum(-array68[index],
                    multiply(toFloat(rampIndex), rampStep));
                array68[index] = add(array68[index], amount);
                array58[index] = subtract(array58[index], amount);
                array60[index] = subtract(array60[index], amount);
            }
            ++rampIndex;
        }
        for (std::int32_t index = selectedCount; index < partitionCount; ++index) {
            if (array68[index] < 0.0f) {
                const float amount = minimum(-array68[index],
                    loadAt<float>(parameters, 0x130));
                array68[index] = add(array68[index], amount);
                array58[index] = subtract(array58[index], amount);
                array60[index] = subtract(array60[index], amount);
            }
        }
    }

    const float blend = loadAt<float>(parameters, 0x134);
    if (0.0f < blend) {
        const float candidate = add(
            multiply(array90[0], constant(0x180636920ULL)),
            multiply(loadAt<float>(blockState, 0x70),
                     constant(0x180636920ULL)));
        const float floor = constant(0x18063c7acULL);
        const float selected = maximum(candidate, floor);
        storeAt(blockState, 0x70, selected);
        const float previous = array60[0];
        const float limited = minimum(previous, selected);
        array60[0] = add(multiply(limited, blend),
                         multiply(subtract(constant(0x180635b7cULL), blend),
                                  previous));
    }

    const auto* const longBounds = loadAt<const std::int32_t*>(parameters, 0x08);
    const auto* const lowerBounds = loadAt<const float*>(parameters, 0xa0);
    for (std::int32_t band = 0; band < longCount; ++band) {
        const std::int32_t first = longBounds[band * 2];
        const std::int32_t last = longBounds[band * 2 + 1];
        std::int32_t minimumBits = loadBits(array60, first);
        for (std::int32_t index = first + 1; index <= last; ++index) {
            const std::int32_t bits = loadBits(array60, index);
            if (bits < minimumBits)
                minimumBits = bits;
        }
        const std::int32_t floorBits = loadBits(lowerBounds, band);
        if (minimumBits <= floorBits)
            minimumBits = floorBits;
        storeBits(output48, band, minimumBits);
    }

    if (rowPath != 0) {
        const auto* const shortRanges = loadAt<const std::int32_t*>(parameters, 0x10);
        float* const rowDifferences = loadAt<float*>(blockState, 0x30);
        for (std::int32_t band = 0; band < shortCount; ++band) {
            const std::int32_t first = shortRanges[band * 2];
            const std::int32_t last = shortRanges[band * 2 + 1];
            if (band != 0 || blend <= 0.0f) {
                float rowSum = 0.0f;
                std::int32_t count = 0;
                for (std::int32_t index = first; index <= last; ++index) {
                    rowSum = add(rowSum, array60[index]);
                    count = addSigned(count, 1);
                }
                rowDifferences[band] = subtract(
                    array70[band], divide(rowSum, toFloat(count)));
            } else {
                float minimumValue = array60[first];
                for (std::int32_t index = first + 1; index <= last; ++index)
                    minimumValue = minimum(minimumValue, array60[index]);
                rowDifferences[band] = subtract(array70[band], minimumValue);
            }
        }

        const float offset = loadAt<float>(parameters, 0x80);
        const float* const lower = loadAt<const float*>(parameters, 0xa8);
        for (std::int32_t row = 0; row < 8; ++row) {
            const auto* const rowSeed = static_cast<const float*>(
                loadAt<void*>(workspace,
                    static_cast<std::size_t>(row + 1) * sizeof(void*)));
            float rowSum = 0.0f;
            std::int32_t count = 0;
            float* const outputRow = outputRows[row];
            for (std::int32_t band = 0; band < shortCount; ++band) {
                const float candidate = add(
                    subtract(rowSeed[band], rowDifferences[band]), offset);
                float value = lower[band];
                if (greater(candidate, lower[band])) {
                    rowSum = add(rowSum, candidate);
                    count = addSigned(count, 1);
                    value = candidate;
                }
                outputRow[band] = value;
            }
            array88[row] = count > 0 ? divide(rowSum, toFloat(count)) :
                constant(0x18063aed8ULL);
        }
    }

    std::uint16_t flags = 0;
    if (processingMode < 0x21) {
        storeAt(channel, 0x240, flags);
    } else {
        flags = loadAt<std::uint16_t>(channel, 0x240);
    }
    if ((flags & 1u) != 0 && blockType != 2) {
        const auto* const bounds = loadAt<const std::int32_t*>(parameters, 0x18);
        const std::int32_t first = bounds[loadAt<std::int32_t>(parameters, 0x150)];
        const std::int32_t middle = bounds[loadAt<std::int32_t>(parameters, 0x154)];
        const std::int32_t end = bounds[longCount];
        float firstSum = constant(0x180635b7cULL);
        float totalSum = constant(0x180635b7cULL);
        for (std::int32_t index = first; index < middle; ++index)
            firstSum = add(firstSum, source0[index]);
        for (std::int32_t index = middle; index < end; ++index)
            totalSum = add(totalSum, source0[index]);
        const float firstMean = divide(firstSum, toFloat(middle - first));
        const float totalMean = divide(totalSum, toFloat(end - first));
        if (divide(firstMean, totalMean) < constant(0x1806372b0ULL))
            storeAt(channel, 0x240, static_cast<std::uint16_t>(flags & 0xfffeu));
    }

    if (loadAt<std::int16_t>(channel, 0x240) != 0 && blockType != 2) {
        for (std::int32_t index = 0; index < shortCount; ++index)
            array80[index] = 1.0e30f;
        for (std::int32_t row = 0; row < 8; ++row) {
            for (std::int32_t index = 0; index < shortCount; ++index) {
                const float value = outputRows[row][index];
                if (value < array80[index])
                    array80[index] = value;
            }
        }

        const std::uint16_t currentFlags = loadAt<std::uint16_t>(channel, 0x240);
        const std::uint64_t offsetBase =
            (currentFlags & 2u) == 0 ? 0x18063c7c0ULL : 0x18063c7b0ULL;
        for (std::int32_t index = 0; index < shortCount; ++index) {
            const std::uint32_t offsetBits = modelWord(
                staticData, offsetBase + static_cast<std::uint64_t>(index & 3) * 4);
            array80[index] = add(array80[index], floatFromBits(offsetBits));
        }

        const auto* const longBandBounds = loadAt<const std::int32_t*>(parameters, 0x18);
        const auto* const shortBandBounds = loadAt<const std::int32_t*>(parameters, 0x20);
        std::int32_t longIndex = 0;
        float differenceSum = 0.0f;
        for (std::int32_t shortBand = 0; shortBand < shortCount; ++shortBand) {
            const std::int32_t shortEdge = shortBandBounds[shortBand];
            while (longIndex < longCount &&
                   longBandBounds[longIndex] <= shortEdge) {
                const float value = output48[longIndex] - array80[shortBand];
                differenceSum = add(differenceSum, value);
                ++longIndex;
            }
        }
        if (differenceSum > 0.0f) {
            const bool alternate = (currentFlags & 2u) != 0;
            const float threshold = constant(
                alternate ? 0x1806372a8ULL : 0x18063b73cULL);
            const float decrement = constant(0x18063aeb4ULL);
            longIndex = 0;
            for (std::int32_t shortBand = 0; shortBand < shortCount; ++shortBand) {
                const std::int32_t shortEdge = shortBandBounds[shortBand];
                while (longIndex < longCount &&
                       longBandBounds[longIndex] <= shortEdge) {
                    const float difference = output48[longIndex] - array80[shortBand];
                    if (threshold < difference) {
                        if (decrement <= difference)
                            output48[longIndex] = subtract(output48[longIndex], decrement);
                        else
                            output48[longIndex] = array80[shortBand];
                    }
                    ++longIndex;
                }
            }
        }
    }

    (void)PushPsychoacousticHistory(pointerAt(blockState, 0x58), output48);
    runHistoryFilter(pointerAt(blockState, 0x58),
        loadAt<std::uint32_t>(parameters, 0x13c),
        loadAt<std::uint32_t>(parameters, 0x140),
        loadAt<std::uint32_t>(parameters, 0x138), longCount, output48);

    if (rowPath != 0) {
        const float substituted = constant(0x180636948ULL);
        for (std::int32_t row = 0; row < 8; ++row) {
            (void)PushPsychoacousticHistory(pointerAt(blockState, 0x60),
                                            outputRows[row]);
            float second;
            float third;
            if (loadAt<std::uint8_t>(blockState, 0x78) != 0 || row > 1) {
                third = loadAt<float>(parameters, 0x14c);
                second = loadAt<float>(parameters, 0x148);
            } else if (row == 0) {
                third = substituted;
                second = substituted;
            } else {
                third = substituted;
                second = loadAt<float>(parameters, 0x148);
            }
            runHistoryFilter(pointerAt(blockState, 0x60),
                bitsFromFloat(second), bitsFromFloat(third),
                loadAt<std::uint32_t>(parameters, 0x144),
                shortCount, outputRows[row]);
        }
        const float* const rowAdd = loadAt<const float*>(parameters, 0x178);
        for (std::int32_t row = 0; row < 8; ++row)
            for (std::int32_t index = 0; index < shortCount; ++index)
                outputRows[row][index] = add(rowAdd[index], outputRows[row][index]);
    }

    const float* const longAdd = loadAt<const float*>(parameters, 0x78);
    for (std::int32_t index = 0; index < longCount; ++index)
        output48[index] = add(longAdd[index], output48[index]);
    if (rowPath != 0) {
        const float* const shortAdd = loadAt<const float*>(parameters, 0x68);
        for (std::int32_t row = 0; row < 8; ++row)
            for (std::int32_t index = 0; index < shortCount; ++index)
                outputRows[row][index] = add(shortAdd[index], outputRows[row][index]);
    }

    EncodePsychoacousticFloatsInPlace(output48, longCount, staticData);
    if (rowPath != 0) {
        for (std::int32_t row = 0; row < 8; ++row)
            EncodePsychoacousticFloatsInPlace(outputRows[row], shortCount, staticData);
    }
    if (loadAt<std::int32_t>(parameters, 0x198) != 0 && longCount > 0) {
        const float* const factors = loadAt<const float*>(parameters, 0x180);
        const float* const values = loadAt<const float*>(blockState, 0x38);
        for (std::int32_t index = 0; index < longCount; ++index) {
            const float scaled = multiply(factors[index], values[index]);
            const float current = output48[index];
            output48[index] = current <= scaled ? scaled : current;
        }
    }

    storeAt(blockState, 0x74, blockType);
    storeAt(blockState, 0x78, rowPath);
    return 0;
}

}  // namespace catb::aac::recovered
