#include "pam_stereo_selection.h"
#include "pam_scalar_math.h"
#include "psychoacoustic_grouping.h"
#include "detail/portable_numeric.h"

#include <cfloat>
#include <cstddef>
#include <cstdint>
#include <cstring>
// #include <immintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {
namespace {

constexpr char kStereoSourceFile[] =
    "d:\\bwa\\c21549c5-e2f3-0\\coreaudiowin-50.3\\srcroot\\source\\audiocodecs\\source\\audiocodecs\\codecs\\mpeg4\\aacencoder\\ms_stereo.c";

constexpr std::size_t kTableF9B8Words = 19;
constexpr std::size_t kCaeAxisX = 0;
constexpr std::size_t kCaeAxisY = 6;
constexpr std::size_t kC640Lower = 11;
constexpr std::size_t kC640Upper = 12;
constexpr std::size_t kC640Output = 15;
constexpr std::size_t kC640Default = 16;

float fromBits(const std::uint32_t bits) noexcept
{
    float value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

float constant(const PamStereoSelectionStaticData& data,
               const PamStereoSelectionFloatConstant which) noexcept
{
    return fromBits(data.floatConstantBits[static_cast<std::uint32_t>(which)]);
}

float tableFloat(const PamStereoSelectionStaticData& data,
                 const std::size_t index) noexcept
{
    return fromBits(data.f9b8TableWords[index]);
}

#if 0  // Retained original scalar SSE helpers and bitcast.
float addF(const float lhs, const float rhs) noexcept
{ return _mm_cvtss_f32(_mm_add_ss(_mm_set_ss(lhs), _mm_set_ss(rhs))); }
float subF(const float lhs, const float rhs) noexcept
{ return _mm_cvtss_f32(_mm_sub_ss(_mm_set_ss(lhs), _mm_set_ss(rhs))); }
float mulF(const float lhs, const float rhs) noexcept
{ return _mm_cvtss_f32(_mm_mul_ss(_mm_set_ss(lhs), _mm_set_ss(rhs))); }
float divF(const float lhs, const float rhs) noexcept
{ return _mm_cvtss_f32(_mm_div_ss(_mm_set_ss(lhs), _mm_set_ss(rhs))); }
float maxF(const float first, const float second) noexcept
{ return _mm_cvtss_f32(_mm_max_ss(_mm_set_ss(first), _mm_set_ss(second))); }
float xorMask(const float value, const std::uint32_t mask) noexcept
{
    const std::uint32_t bits = static_cast<std::uint32_t>(
        _mm_cvtsi128_si32(_mm_castps_si128(_mm_set_ss(value))));
    return fromBits(bits ^ mask);
}
#endif

float addF(const float lhs, const float rhs) noexcept
{
    return detail::AddFloat32(lhs, rhs);
}
float subF(const float lhs, const float rhs) noexcept
{
    return detail::SubtractFloat32(lhs, rhs);
}
float mulF(const float lhs, const float rhs) noexcept
{
    return detail::MultiplyFloat32(lhs, rhs);
}
float divF(const float lhs, const float rhs) noexcept
{
    return detail::DivideFloat32(lhs, rhs);
}
float maxF(const float first, const float second) noexcept
{
    return detail::MaxFloat32SecondOnTie(first, second);
}

float xorMask(const float value, const std::uint32_t mask) noexcept
{
    std::uint32_t bits;
    std::memcpy(&bits, &value, sizeof(bits));
    return fromBits(bits ^ mask);
}

float encodeFloat(const float value, const PamStereoSelectionBindings& bindings) noexcept
{
    const std::uint32_t bits = ConvertPsychoacousticFloatToEncodedWord(
        value, *bindings.encodedFloatModel);
    return fromBits(bits);
}

std::int32_t signedFromBits(const std::uint32_t bits) noexcept
{
    if (bits <= 0x7fffffffu)
        return static_cast<std::int32_t>(bits);
    return static_cast<std::int32_t>(static_cast<std::int64_t>(bits) - 0x100000000LL);
}

std::int32_t cellIndex(const std::int32_t rowStride,
                       const std::int32_t row,
                       const std::int32_t column) noexcept
{
    const std::uint32_t product = static_cast<std::uint32_t>(rowStride) *
                                  static_cast<std::uint32_t>(row);
    return signedFromBits(product + static_cast<std::uint32_t>(column));
}

void copyTableVector(const std::uint32_t (&words)[4], float (&values)[4]) noexcept
{
    std::memcpy(values, words, sizeof(values));
}

float interpolatePsychoacousticCurve(float* const first,
                                     float* const second,
                                     const float position,
                                     const PamStereoSelectionBindings& bindings)
{
    const PamStereoSelectionStaticData& data = *bindings.staticData;
    std::int32_t interval = 0;
    if (constant(data, PamStereoSelectionFloatConstant::CurveInitialLimit) < position) {
        std::size_t point = kC640Upper;
        for (;;) {
            if (point > 13)
                break;
            ++point;
            ++interval;
            const float next = tableFloat(data, point);
            if (!(next <= position && position != next))
                break;
        }
    }

    float scale = tableFloat(data, kC640Default);
    if (interval != 0) {
        const std::size_t offset = static_cast<std::size_t>(interval);
        const float lower = tableFloat(data, kC640Lower + offset);
        const float upper = tableFloat(data, kC640Upper + offset);
        const float outputLower = tableFloat(data, kC640Output + offset);
        const float outputUpper = tableFloat(data, kC640Default + offset);
        const float positionDelta = subF(position, lower);
        const float outputDelta = subF(outputUpper, outputLower);
        const float numerator = mulF(positionDelta, outputDelta);
        const float denominator = subF(upper, lower);
        scale = addF(divF(numerator, denominator), outputLower);
    }

    scale = encodeFloat(scale, bindings);
    *first = mulF(scale, *first);
    *second = mulF(scale, *second);
    return scale;
}

void interpolateStereoPlanes(const float firstMetric,
                             const float secondMetric,
                             float* const firstOutput,
                             float* const secondOutput,
                             const float firstCoordinate,
                             const float secondCoordinate,
                             const float* const firstTable,
                             const float* const secondTable,
                             const float firstFloor,
                             const float secondFloor,
                             const PamStereoSelectionBindings& bindings)
{
    const PamStereoSelectionStaticData& data = *bindings.staticData;
    const float maximum = constant(data, PamStereoSelectionFloatConstant::CurveMaximum);
    float firstValue = firstMetric;
    if (secondMetric <= firstMetric)
        firstValue = secondMetric;

    std::int32_t xInterval = 0;
    float x = firstCoordinate;
    if (x <= maximum) {
        if (0.0f <= x) {
            if (0.0f < x) {
                std::size_t point = kCaeAxisX;
                for (;;) {
                    if (point > 3)
                        break;
                    ++point;
                    ++xInterval;
                    const float next = tableFloat(data, point);
                    if (!(next <= x && x != next))
                        break;
                }
            }
        } else {
            x = 0.0f;
        }
    } else {
        xInterval = 4;
        x = maximum;
    }

    std::int32_t yInterval = 0;
    float y = secondCoordinate;
    if (y <= maximum) {
        if (0.0f <= y) {
            if (0.0f < y) {
                std::size_t point = kCaeAxisY;
                for (;;) {
                    if (point > 9)
                        break;
                    ++point;
                    ++yInterval;
                    const float next = tableFloat(data, point);
                    if (!(next <= y && y != next))
                        break;
                }
            }
        } else {
            y = 0.0f;
        }
    } else {
        yInterval = 4;
        y = maximum;
    }

    std::int32_t xCell = xInterval - 1;
    if (xCell < 0)
        xCell = 0;
    std::int32_t yCell = yInterval - 1;
    if (yCell < 0)
        yCell = 0;

    const std::size_t xIndex = static_cast<std::size_t>(xCell);
    const std::size_t yIndex = static_cast<std::size_t>(yCell);
    const float xUpper = tableFloat(data, kCaeAxisX + xIndex + 1);
    const float yUpper = tableFloat(data, kCaeAxisY + yIndex + 1);
    const float upperXDelta = subF(xUpper, x);
    const float lowerXDelta = subF(x, tableFloat(data, kCaeAxisX + xIndex));
    const float upperYDelta = subF(yUpper, y);
    const float lowerYDelta = subF(y, tableFloat(data, kCaeAxisY + yIndex));
    const float spanX = subF(xUpper, tableFloat(data, kCaeAxisX + xIndex));
    const float spanY = subF(yUpper, tableFloat(data, kCaeAxisY + yIndex));
    const float area = mulF(spanX, spanY);
    const float areaScale = divF(maximum, area);

    const std::size_t rowBase = xIndex * 5 + yIndex;
    const float firstCell0 = firstTable[rowBase];
    const float firstCell1 = firstTable[rowBase + 1];
    const float firstCell5 = firstTable[rowBase + 5];
    const float firstCell6 = firstTable[rowBase + 6];

    float weightedFirstX = addF(mulF(upperXDelta, firstCell0),
                                mulF(lowerXDelta, firstCell5));
    float weightedNextX = addF(mulF(upperXDelta, firstCell1),
                               mulF(lowerXDelta, firstCell6));
    const float weightedFirstY = mulF(weightedFirstX, upperYDelta);
    const float weightedNextY = mulF(weightedNextX, lowerYDelta);
    float firstBlend = mulF(addF(weightedFirstY, weightedNextY), areaScale);

    float firstSignScale = constant(data, PamStereoSelectionFloatConstant::CurveNegativeScale);
    if (0.0f <= firstBlend)
        firstSignScale = constant(data, PamStereoSelectionFloatConstant::CurvePositiveScale);
    float encodedFirst = mulF(mulF(firstSignScale, firstBlend), secondFloor);
    encodedFirst = encodeFloat(encodedFirst, bindings);
    float firstResult = mulF(encodedFirst, firstValue);
    if (firstFloor <= firstResult)
        *firstOutput = firstResult;
    else
        *firstOutput = firstFloor;

    const float secondCell0 = secondTable[rowBase];
    const float secondCell1 = secondTable[rowBase + 1];
    const float secondCell5 = secondTable[rowBase + 5];
    const float secondCell6 = secondTable[rowBase + 6];

    weightedFirstX = addF(mulF(upperXDelta, secondCell0),
                          mulF(lowerXDelta, secondCell5));
    weightedNextX = addF(mulF(upperXDelta, secondCell1),
                         mulF(lowerXDelta, secondCell6));
    const float weightedSecondY = mulF(weightedFirstX, upperYDelta);
    const float weightedNextSecondY = mulF(weightedNextX, lowerYDelta);
    const float secondBlend = mulF(addF(weightedSecondY, weightedNextSecondY), areaScale);

    float secondSignScale = constant(data, PamStereoSelectionFloatConstant::CurvePositiveScale);
    if (secondBlend < 0.0f)
        secondSignScale = constant(data, PamStereoSelectionFloatConstant::CurveNegativeScale);
    float encodedSecond = mulF(secondSignScale, secondBlend);
    encodedSecond = encodeFloat(encodedSecond, bindings);
    const float secondResult = mulF(encodedSecond, firstValue);
    if (firstFloor <= secondResult)
        *secondOutput = secondResult;
    else
        *secondOutput = firstFloor;
}

void smoothStereoPlanes(float* const first,
                        float* const second,
                        const float position,
                        const float scale,
                        const PamStereoSelectionBindings& bindings)
{
    const PamStereoSelectionStaticData& data = *bindings.staticData;
    float output = constant(data, PamStereoSelectionFloatConstant::PostprocessDefault);
    if (position <= constant(data, PamStereoSelectionFloatConstant::PostprocessLimit)) {
        if (position <= constant(data, PamStereoSelectionFloatConstant::PostprocessKnee)) {
            if (position <= constant(data, PamStereoSelectionFloatConstant::PostprocessLowerKnee)) {
                output = 0.0f;
            } else {
                output = divF(mulF(
                    subF(position, constant(data, PamStereoSelectionFloatConstant::PostprocessLowerKnee)),
                    constant(data, PamStereoSelectionFloatConstant::PostprocessDefault)),
                    constant(data, PamStereoSelectionFloatConstant::PostprocessScale));
            }
        } else {
            output = subF(divF(mulF(
                subF(position, constant(data, PamStereoSelectionFloatConstant::PostprocessKnee)),
                0.0f),
                constant(data, PamStereoSelectionFloatConstant::PostprocessUpperScale)),
                0.0f);
        }
    }

    float encoded = mulF(output, scale);
    encoded = encodeFloat(encoded, bindings);
    *first = mulF(encoded, *first);
    *second = mulF(encoded, *second);
}

// Original 40CA00, selected by 40C700 and inlined selector checks in
// 40CF20/40D840. Its C decompiler flattened the horizontal reductions;
// 40CA80..40CAC4 keeps two pairs before their final sum.
float normalizedCorrelationPacked(const float* first, const float* second,
                                  std::int32_t begin, std::int32_t end,
                                  const PamStereoSelectionBindings& bindings)
{
#if 0  // Retained SSE reciprocal-square-root and horizontal-reduction path.
    __m128 epsilon;
    std::memcpy(&epsilon, bindings.staticData->vectorFB10, sizeof(epsilon));
    __m128 firstSum = _mm_setzero_ps();
    __m128 secondSum = _mm_setzero_ps();
    __m128 productSum = _mm_setzero_ps();
    for (std::int32_t index = begin; index < end; index += 4) {
        const __m128 a = _mm_add_ps(_mm_loadu_ps(first + index), epsilon);
        const __m128 b = _mm_add_ps(_mm_loadu_ps(second + index), epsilon);
        const __m128 sqrtA = _mm_mul_ps(_mm_rsqrt_ps(a), a);
        const __m128 sqrtB = _mm_mul_ps(_mm_rsqrt_ps(b), b);
        firstSum = _mm_add_ps(firstSum, a);
        secondSum = _mm_add_ps(secondSum, b);
        productSum = _mm_add_ps(productSum, _mm_mul_ps(sqrtB, sqrtA));
    }
    firstSum = _mm_add_ps(firstSum, _mm_shuffle_ps(firstSum, firstSum, 0x39));
    secondSum = _mm_add_ps(secondSum, _mm_shuffle_ps(secondSum, secondSum, 0x39));
    productSum = _mm_add_ps(productSum, _mm_shuffle_ps(productSum, productSum, 0x39));
    const __m128 a = _mm_add_ps(_mm_shuffle_ps(firstSum, firstSum, 0x4e), firstSum);
    const __m128 b = _mm_add_ps(_mm_shuffle_ps(secondSum, secondSum, 0x4e), secondSum);
    const __m128 products = _mm_add_ps(
        _mm_shuffle_ps(productSum, productSum, 0x4e), productSum);
    return _mm_cvtss_f32(_mm_mul_ps(
        _mm_mul_ps(_mm_rsqrt_ps(b), _mm_rsqrt_ps(a)), products));
#endif
    const auto add = [](float first, float second) noexcept {
#if FLT_EVAL_METHOD == 0
        return first + second;
#else
        return addF(first, second);
#endif
    };
    const auto multiply = [](float first, float second) noexcept {
#if FLT_EVAL_METHOD == 0
        return first * second;
#else
        return mulF(first, second);
#endif
    };
    float epsilon[4];
    std::memcpy(epsilon, bindings.staticData->vectorFB10, sizeof(epsilon));
    float firstSum[4]{};
    float secondSum[4]{};
    float productSum[4]{};
    for (std::int32_t index = begin; index < end; index += 4) {
        for (int lane = 0; lane < 4; ++lane) {
            const float a = add(first[index + lane], epsilon[lane]);
            const float b = add(second[index + lane], epsilon[lane]);
            const float sqrtA = multiply(detail::ReciprocalSquareRootEstimateFloat32(a), a);
            const float sqrtB = multiply(detail::ReciprocalSquareRootEstimateFloat32(b), b);
            firstSum[lane] = add(firstSum[lane], a);
            secondSum[lane] = add(secondSum[lane], b);
            productSum[lane] = add(productSum[lane], multiply(sqrtB, sqrtA));
        }
    }
    float foldedFirst[4], foldedSecond[4], foldedProducts[4];
    for (int lane = 0; lane < 4; ++lane) {
        foldedFirst[lane] = add(firstSum[lane], firstSum[(lane + 1) & 3]);
        foldedSecond[lane] = add(secondSum[lane], secondSum[(lane + 1) & 3]);
        foldedProducts[lane] = add(productSum[lane], productSum[(lane + 1) & 3]);
    }
    const float a = add(foldedFirst[2], foldedFirst[0]);
    const float b = add(foldedSecond[2], foldedSecond[0]);
    const float products = add(foldedProducts[2], foldedProducts[0]);
    return multiply(multiply(detail::ReciprocalSquareRootEstimateFloat32(b),
                             detail::ReciprocalSquareRootEstimateFloat32(a)), products);
}

float normalizedCorrelation(const float* const first,
                            const float* const second,
                            const std::int32_t begin,
                            const std::int32_t end,
                            const PamStereoSelectionBindings& bindings)
{
    if (bindings.cpuSelector > 0)
        return normalizedCorrelationPacked(first, second, begin, end, bindings);
    const float initial = constant(*bindings.staticData,
                                   PamStereoSelectionFloatConstant::CorrelationInitialSum);
    float productSum = 0.0f;
    float firstSum = initial;
    float secondSum = initial;
    std::int32_t index = begin;

    while (index < end && end - index >= 4) {
        const float a0 = first[index];
        const float b0 = second[index];
        const float a1 = first[index + 1];
        const float b1 = second[index + 1];
        const float a2 = first[index + 2];
        const float b2 = second[index + 2];
        const float a3 = first[index + 3];
        const float b3 = second[index + 3];

        const float sqrtA0 = EvaluatePamNonnegativeSqrtSelectorZero(a0);
        const float sqrtB0 = EvaluatePamNonnegativeSqrtSelectorZero(b0);
        const float sqrtA1 = EvaluatePamNonnegativeSqrtSelectorZero(a1);
        const float sqrtB1 = EvaluatePamNonnegativeSqrtSelectorZero(b1);
        const float sqrtA2 = EvaluatePamNonnegativeSqrtSelectorZero(a2);
        const float sqrtB2 = EvaluatePamNonnegativeSqrtSelectorZero(b2);
        const float sqrtA3 = EvaluatePamNonnegativeSqrtSelectorZero(a3);
        const float sqrtB3 = EvaluatePamNonnegativeSqrtSelectorZero(b3);

        productSum = addF(addF(addF(addF(mulF(sqrtA0, sqrtB0), productSum),
                                      mulF(sqrtA1, sqrtB1)),
                                  mulF(sqrtA2, sqrtB2)),
                              mulF(sqrtA3, sqrtB3));
        firstSum = addF(addF(addF(addF(a0, firstSum), a1), a2), a3);
        secondSum = addF(addF(addF(addF(b0, secondSum), b1), b2), b3);
        index += 4;
    }

    while (index < end) {
        const float firstValue = first[index];
        const float secondValue = second[index];
        const float sqrtSecond = EvaluatePamNonnegativeSqrtSelectorZero(secondValue);
        const float sqrtFirst = EvaluatePamNonnegativeSqrtSelectorZero(firstValue);
        firstSum = addF(firstSum, firstValue);
        secondSum = addF(secondSum, secondValue);
        productSum = addF(productSum, mulF(sqrtSecond, sqrtFirst));
        ++index;
    }

    const float sqrtSecondSum = EvaluatePamNonnegativeSqrtSelectorZero(secondSum);
    const float sqrtFirstSum = EvaluatePamNonnegativeSqrtSelectorZero(firstSum);
    return divF(productSum, mulF(sqrtSecondSum, sqrtFirstSum));
}

template <class T>
T loadValue(const void* const base, const std::size_t offset) noexcept
{
    T value;
    std::memcpy(&value, static_cast<const std::uint8_t*>(base) + offset, sizeof(value));
    return value;
}

std::int32_t loadInt32(const void* const base, const std::size_t offset) noexcept
{
    return loadValue<std::int32_t>(base, offset);
}

void* analyzeLongWindow(float* bandValuesA,
                        float* bandValuesB,
                        void* candidateValuesA,
                        void* candidateValuesB,
                        void* bandContextA,
                        void* pairedContextA,
                        void* decisionContextA,
                        std::int32_t bandCount,
                        const std::int32_t* sourceValues,
                        const float* thresholdTable,
                        void* decisionContextB,
                        const PamStereoSelectionBindings& bindings);

void* analyzeShortWindow(float* bandValuesA,
                         float* bandValuesB,
                         void* candidateValuesA,
                         void* candidateValuesB,
                         void* bandContextB,
                         void* pairedContextB,
                         void* decisionContextB,
                         std::uint32_t bandCount,
                         std::int32_t rowStride,
                         std::uint32_t rowCount,
                         std::int32_t* rowMetadata,
                         std::int32_t* sampleOffsets,
                         const float* thresholdTable,
                         void* decisionContextA,
                         const PamStereoSelectionBindings& bindings);

}  // namespace

}  // namespace catb::aac::recovered

namespace catb::aac::recovered {

float ComputePamNormalizedCorrelation(
    std::int32_t begin, std::int32_t end,
    const float* first, const float* second,
    const PamStereoSelectionBindings& bindings)
{
    return normalizedCorrelation(first, second, begin, end, bindings);
}

void* UpdatePamStereoBandSelections(
    std::uint8_t* decisionState,
    std::uint8_t* bandState,
    std::uint8_t* pairedBandState,
    std::uint8_t* candidateStateA,
    std::uint8_t* candidateStateB,
    float* thresholdTable,
    const std::int32_t firstBand,
    const std::int32_t processingFlags,
    const PamStereoSelectionBindings& bindings)
{
    std::int32_t* const decisionCodes = reinterpret_cast<std::int32_t*>(decisionState + 0x10);
    const float* const decisionScale = reinterpret_cast<const float*>(decisionState + 0x4);
    const std::int32_t debugMode = loadInt32(decisionState, 0x8);
    const std::int32_t initialIterationCount = loadInt32(decisionState, 0x1f0);
    void* const decisionContextA = loadValue<void*>(decisionState, 0x1f8);
    void* const decisionContextB = loadValue<void*>(decisionState, 0x200);

    float** const bandSamples = reinterpret_cast<float**>(bandState);
    void* const bandContextA = loadValue<void*>(bandState, 0x8);
    void* const bandContextB = loadValue<void*>(bandState, 0x10);
    float* const bandSpectrum = reinterpret_cast<float*>(bandState + 0x18);
    float* const bandValuesA = reinterpret_cast<float*>(bandState + 0x1f8);
    float* const bandValuesB = reinterpret_cast<float*>(bandState + 0x3d8);
    const std::int32_t windowMode = loadInt32(bandState, 0x5c0);
    const std::int32_t rowStride = loadInt32(bandState, 0x5cc);
    const std::int32_t bandCount = loadInt32(bandState, 0x5d0);
    const std::int32_t rowCount = loadInt32(bandState, 0x5d4);
    std::int32_t* const sampleCounts = reinterpret_cast<std::int32_t*>(bandState + 0x5f8);
    std::int32_t* const sampleOffsets = reinterpret_cast<std::int32_t*>(bandState + 0x7d8);
    std::int32_t* const bandFlags = reinterpret_cast<std::int32_t*>(bandState + 0x9d4);

    float** const pairedSamples = reinterpret_cast<float**>(pairedBandState);
    float* const pairedSpectrum = reinterpret_cast<float*>(pairedBandState + 0x18);
    float* const pairedValuesA = reinterpret_cast<float*>(pairedBandState + 0x1f8);
    float* const pairedValuesB = reinterpret_cast<float*>(pairedBandState + 0x3d8);

    float** const candidateSamplesA = reinterpret_cast<float**>(candidateStateA);
    float* const candidateSpectrumA = reinterpret_cast<float*>(candidateStateA + 0x18);
    float* const candidateValuesA1 = reinterpret_cast<float*>(candidateStateA + 0x1f8);
    float* const candidateValuesA2 = reinterpret_cast<float*>(candidateStateA + 0x3d8);

    float** const candidateSamplesB = reinterpret_cast<float**>(candidateStateB);
    float* const candidateSpectrumB = reinterpret_cast<float*>(candidateStateB + 0x18);
    float* const candidateValuesB1 = reinterpret_cast<float*>(candidateStateB + 0x1f8);
    float* const candidateValuesB2 = reinterpret_cast<float*>(candidateStateB + 0x3d8);

    std::int32_t splitPoint = 0;
    if (initialIterationCount > 0) {
        const float splitThreshold = thresholdTable[windowMode == 2 ? 0xf1 : 0xf2];
        splitPoint = detail::TruncateFloatToInt32(splitThreshold);
        if (initialIterationCount <= 2) {
            if (windowMode == 2) {
                void* const rowMetadata = bandState + 0x5d8;
                (void)analyzeShortWindow(
                    bandValuesA, pairedValuesA, candidateValuesA1, candidateValuesB1,
                    bandContextB, loadValue<void*>(pairedBandState, 0x10),
                    decisionContextB, static_cast<std::uint32_t>(bandCount), rowStride,
                    static_cast<std::uint32_t>(rowCount),
                    static_cast<std::int32_t*>(rowMetadata), sampleOffsets,
                    thresholdTable, decisionState + 0x208, bindings);
            } else {
                (void)analyzeLongWindow(
                    bandValuesA, pairedValuesA, candidateValuesA1, candidateValuesB1,
                    bandContextA, loadValue<void*>(pairedBandState, 0x8),
                    decisionContextA, bandCount,
                    sampleOffsets, thresholdTable,
                    decisionState + 0x208, bindings);
            }
        }
    }

    for (std::int32_t row = 0; row < loadInt32(bandState, 0x5d4); ++row) {
        for (std::int32_t column = 0; column < firstBand; ++column) {
            const std::int32_t index = cellIndex(rowStride, row, column);
            bandFlags[index] = decisionCodes[index];
        }
    }

    for (std::int32_t row = 0; row < loadInt32(bandState, 0x5d4); ++row) {
        for (std::int32_t column = firstBand;
             column < loadInt32(bandState, 0x5d0); ++column) {
            const std::int32_t index = cellIndex(rowStride, row, column);
            const std::int32_t sampleOffset = sampleOffsets[index];
            const std::int32_t sampleCount = sampleCounts[index];
            const std::uint32_t modeBits = static_cast<std::uint32_t>(processingFlags);
            const std::int32_t metricSelector =
                ((modeBits - 0x20u) & 0xffffffdfu) == 0 ? bindings.cpuSelector : 0;
            void* status = DispatchPamBandProduct(
                *candidateSamplesA + sampleOffset, candidateValuesA1 + index,
                sampleCount, candidateValuesA2 + index, bindings.errorFactory,
                metricSelector);
            if (status != nullptr)
                return bindings.reportError(kStereoSourceFile, 0x254, nullptr, status);

            status = DispatchPamBandProduct(
                *candidateSamplesB + sampleOffset, candidateValuesB1 + index,
                sampleCount, candidateValuesB2 + index, bindings.errorFactory,
                metricSelector);
            if (status != nullptr)
                return bindings.reportError(kStereoSourceFile, 0x254, nullptr, status);
        }
    }

    switch (debugMode) {
    case 0: {
        float positiveSum = 0.0f;
        float negativeMagnitudeSum = 0.0f;
        const std::uint32_t dispatchBits = static_cast<std::uint32_t>(processingFlags);
        const bool useSpectrumThreshold =
            ((dispatchBits - 0x40u) & 0xffffffdfu) == 0;
        const std::int32_t currentRowCount = loadInt32(bandState, 0x5d4);
        const std::int32_t currentBandCount = loadInt32(bandState, 0x5d0);

        if (currentRowCount > 0) {
            const float signMask = constant(*bindings.staticData,
                                            PamStereoSelectionFloatConstant::NegativeSignMask);
            std::uint32_t signMaskBits;
            std::memcpy(&signMaskBits, &signMask, sizeof(signMaskBits));
            const float spectrumScaleValue = constant(
                *bindings.staticData, PamStereoSelectionFloatConstant::SpectrumScale);

            for (std::int32_t row = 0; row < currentRowCount; ++row) {
                for (std::int32_t column = firstBand; column < currentBandCount; ++column) {
                    const std::int32_t index = cellIndex(rowStride, row, column);
                    float value = addF(bandValuesB[index], pairedValuesB[index]);
                    value = mulF(value, *decisionScale);
                    value = subF(value, candidateValuesA2[index]);
                    value = subF(value, candidateValuesB2[index]);

                    if (useSpectrumThreshold) {
                        const float spectrumA = bandSpectrum[index];
                        const float spectrumB = pairedSpectrum[index];
                        if (0.0f <= value) {
                            const std::int32_t currentIterationCount =
                                loadInt32(decisionState, 0x1f0);
                            if (currentIterationCount > 0 && column < splitPoint) {
                                bandFlags[index] |= 1;
                            } else {
                                float difference = subF(spectrumA, spectrumB);
                                if (!(difference >= 0.0f))
                                    difference = xorMask(difference, signMaskBits);
                                const float peak = maxF(spectrumA, spectrumB);
                                if (mulF(peak, spectrumScaleValue) > difference)
                                    bandFlags[index] |= 1;
                            }
                            positiveSum = addF(positiveSum, value);
                        } else {
                            negativeMagnitudeSum = subF(negativeMagnitudeSum, value);
                        }
                    } else if (0.0f <= value) {
                        bandFlags[index] |= 1;
                        positiveSum = addF(positiveSum, value);
                    } else {
                        negativeMagnitudeSum = subF(negativeMagnitudeSum, value);
                    }
                }
            }
        }

        if (*reinterpret_cast<const std::uint8_t*>(decisionState + 0xc) != 0) {
            const std::uint32_t remainingBandBits =
                static_cast<std::uint32_t>(loadInt32(bandState, 0x5d0)) -
                static_cast<std::uint32_t>(firstBand);
            const std::uint32_t sampleCellBits =
                remainingBandBits * static_cast<std::uint32_t>(loadInt32(bandState, 0x5d4));
            const std::int32_t sampleCellCount = signedFromBits(sampleCellBits);
            const float expectedTotal = mulF(
                static_cast<float>(sampleCellCount),
                constant(*bindings.staticData,
                         PamStereoSelectionFloatConstant::SpectrumCellAllowance));

            if (expectedTotal > negativeMagnitudeSum) {
                for (std::int32_t row = 0; row < loadInt32(bandState, 0x5d4); ++row) {
                    for (std::int32_t column = firstBand;
                         column < loadInt32(bandState, 0x5d0); ++column)
                        bandFlags[cellIndex(rowStride, row, column)] |= 1;
                }
            } else if (positiveSum != 0.0f && expectedTotal > positiveSum) {
                for (std::int32_t row = 0; row < loadInt32(bandState, 0x5d4); ++row) {
                    for (std::int32_t column = firstBand;
                         column < loadInt32(bandState, 0x5d0); ++column) {
                        const std::int32_t index = cellIndex(rowStride, row, column);
                        if ((static_cast<std::uint32_t>(bandFlags[index]) & 1u) != 0)
                            bandFlags[index] ^= 1;
                    }
                }
            }
        }
        break;
    }
    case 1:
        for (std::int32_t row = 0; row < loadInt32(bandState, 0x5d4); ++row) {
            for (std::int32_t column = firstBand;
                 column < loadInt32(bandState, 0x5d0); ++column)
                bandFlags[cellIndex(rowStride, row, column)] |= 1;
        }
        break;
    case 2:
        for (std::int32_t row = 0; row < loadInt32(bandState, 0x5d4); ++row) {
            for (std::int32_t column = firstBand;
                 column < loadInt32(bandState, 0x5d0); ++column) {
                const std::int32_t index = cellIndex(rowStride, row, column);
                if ((static_cast<std::uint32_t>(index) & 1u) != 0)
                    bandFlags[index] |= 1;
            }
        }
        break;
    default:
        return bindings.errorFactory(kStereoSourceFile, 0x2e1, nullptr,
                                     "this is not a valid ms debug mode");
    }

    for (std::int32_t row = 0; row < loadInt32(bandState, 0x5d4); ++row) {
        for (std::int32_t column = firstBand;
             column < loadInt32(bandState, 0x5d0); ++column) {
            const std::int32_t index = cellIndex(rowStride, row, column);
            std::uint32_t decision = static_cast<std::uint32_t>(decisionCodes[index]);
            if ((static_cast<std::uint32_t>(bandFlags[index]) & 1u) != 0)
                decision |= 1u;
            else
                decision &= 0xfffffffeu;
            decisionCodes[index] = signedFromBits(decision);
        }
    }

    for (std::int32_t row = 0; row < loadInt32(bandState, 0x5d4); ++row) {
        for (std::int32_t column = firstBand;
             column < loadInt32(bandState, 0x5d0); ++column) {
            const std::int32_t index = cellIndex(rowStride, row, column);
            const std::uint32_t decision = static_cast<std::uint32_t>(decisionCodes[index]);
            if ((decision & 1u) != 0) {
                const std::int32_t sampleOffset = sampleOffsets[index];
                const std::int32_t sampleCount = sampleCounts[index];
                const std::uint64_t copyByteCount = static_cast<std::uint64_t>(
                    static_cast<std::int64_t>(sampleCount) * 4);

                bandFlags[index] |= 1;
                bandValuesA[index] = candidateValuesA1[index];
                pairedValuesA[index] = candidateValuesB1[index];
                bandSpectrum[index] = candidateSpectrumA[index];
                pairedSpectrum[index] = candidateSpectrumB[index];
                bandValuesB[index] = candidateValuesA2[index];
                pairedValuesB[index] = candidateValuesB2[index];
                std::memmove(*bandSamples + sampleOffset,
                             *candidateSamplesA + sampleOffset,
                             static_cast<std::size_t>(copyByteCount));
                std::memmove(*pairedSamples + sampleOffset,
                             *candidateSamplesB + sampleOffset,
                             static_cast<std::size_t>(copyByteCount));
            } else {
                bandFlags[index] &= ~1;
            }
        }
    }

    return nullptr;
}

}  // namespace catb::aac::recovered

namespace catb::aac::recovered {
namespace {

float absoluteAfterDoubleMask(const float value,
                              const PamStereoSelectionStaticData& data) noexcept
{
    double widened = static_cast<double>(value);
    std::uint64_t bits;
    std::memcpy(&bits, &widened, sizeof(bits));
    const std::uint64_t mask = static_cast<std::uint64_t>(data.mask636960[0]) |
                               (static_cast<std::uint64_t>(data.mask636960[1]) << 32);
    bits &= mask;
    std::memcpy(&widened, &bits, sizeof(widened));
    return static_cast<float>(widened);
}

bool rangesDisjoint(const float* const first,
                    const float* const scratch,
                    const std::int32_t count) noexcept
{
    const std::uintptr_t firstAddress = reinterpret_cast<std::uintptr_t>(first);
    const std::uintptr_t scratchAddress = reinterpret_cast<std::uintptr_t>(scratch);
    const std::uintptr_t lastOffset = static_cast<std::uintptr_t>(count - 1) * sizeof(float);
    return firstAddress + lastOffset < scratchAddress ||
           scratchAddress + lastOffset < firstAddress;
}

void* analyzeLongWindow(float* bandValuesA,
                        float* bandValuesB,
                        void* candidateValuesA,
                        void* candidateValuesB,
                        void* bandContextA,
                        void* pairedContextA,
                        void* decisionContextA,
                        const std::int32_t bandCount,
                        const std::int32_t* sourceValues,
                        const float* thresholdTable,
                        void* decisionContextB,
                        const PamStereoSelectionBindings& bindings)
{
    const PamStereoSelectionStaticData& data = *bindings.staticData;
    float sampleLimit = static_cast<float>(bandCount);
    const float thresholdLimit = thresholdTable[0x3c8 / sizeof(float)];
    if (thresholdLimit <= sampleLimit)
        sampleLimit = thresholdLimit;
    const std::int32_t count = detail::TruncateFloatToInt32(sampleLimit);
    float correlationValues[124];
    float probabilityValues[124];
    const float* const channelMetric = static_cast<const float*>(decisionContextA);

    for (std::int32_t index = 0; index < count; index += 2) {
        const std::int32_t nextIndex = index + 2;
        const std::int32_t secondIndex =
            nextIndex <= bandCount ? nextIndex : bandCount;
        const std::int32_t begin = sourceValues[index];
        const std::int32_t end = sourceValues[secondIndex];
        correlationValues[index] = normalizedCorrelation(
            static_cast<const float*>(bandContextA),
            static_cast<const float*>(pairedContextA), begin, end, bindings);

        const float floor = constant(data, PamStereoSelectionFloatConstant::PairedSmoothFloor);
        float bounded = floor;
        if (floor <= correlationValues[index])
            bounded = correlationValues[index];
        const float maximum = constant(data, PamStereoSelectionFloatConstant::CurveMaximum);
        float clipped = maximum;
        if (bounded <= maximum)
            clipped = bounded;
        const float powered = EvaluatePamFloatPowerSelectorZero(
            subF(constant(data, PamStereoSelectionFloatConstant::PairedSmoothLimit), clipped),
            constant(data, PamStereoSelectionFloatConstant::PairedVarianceScale));
        float shaped = mulF(
            subF(powered, constant(data, PamStereoSelectionFloatConstant::PairedExponentScale)),
            constant(data, PamStereoSelectionFloatConstant::PairedExponentBias));
        if (!(0.0f <= shaped))
            shaped = 0.0f;
        shaped = subF(
            mulF(shaped, constant(data, PamStereoSelectionFloatConstant::PairedExponentOffset)),
            constant(data, PamStereoSelectionFloatConstant::PairedSmoothBias));
        if (!(0.0f <= shaped))
            shaped = 0.0f;
        clipped = maximum;
        if (shaped <= maximum)
            clipped = shaped;
        probabilityValues[index] = clipped;
        probabilityValues[index + 1] = clipped;
    }

    std::int32_t scalarStart = 0;
    if (count > 1 && rangesDisjoint(bandValuesB, correlationValues, count) &&
        rangesDisjoint(bandValuesA, correlationValues, count)) {
        const std::int32_t tail = count & 1;
        const std::int32_t vectorEnd = count - tail;
        float logFirst[2];
        float logSecond[2];
        float expInput[2];
        float expOutput[2];
        float vectorAFA0[4];
        float vectorB810[4];
        float vectorB820[4];
        float vectorFB20[4];
        float vectorFB30[4];
        copyTableVector(data.vectorAFA0, vectorAFA0);
        copyTableVector(data.vectorB810, vectorB810);
        copyTableVector(data.vectorB820, vectorB820);
        copyTableVector(data.vectorFB20, vectorFB20);
        copyTableVector(data.vectorFB30, vectorFB30);

        for (std::int32_t index = 0; index < vectorEnd; index += 2) {
            const float inputFirst[2]{bandValuesB[index], bandValuesB[index + 1]};
            const float inputSecond[2]{bandValuesA[index], bandValuesA[index + 1]};
            bindings.math.logPair(bindings.math.context, inputFirst, logFirst);
            bindings.math.logPair(bindings.math.context, inputSecond, logSecond);
            for (std::int32_t lane = 0; lane < 2; ++lane) {
                float difference = mulF(subF(logSecond[lane], logFirst[lane]),
                                        vectorAFA0[lane]);
                difference = absoluteAfterDoubleMask(difference, data);
                expInput[lane] = mulF(difference, vectorFB30[lane]);
            }
            bindings.math.expPair(bindings.math.context, expInput, expOutput);
            for (std::int32_t lane = 0; lane < 2; ++lane) {
                const float denominator = addF(expOutput[lane], vectorB820[lane]);
                const float ratio = divF(vectorB820[lane], denominator);
                correlationValues[index + lane] = mulF(
                    subF(ratio, vectorB810[lane]), vectorFB20[lane]);
            }
        }
        scalarStart = vectorEnd;
    }

    for (std::int32_t index = scalarStart; index < count; ++index) {
        const float firstLog = EvaluatePamPositiveFloatLogSelectorZero(bandValuesB[index]);
        const float secondLog = EvaluatePamPositiveFloatLogSelectorZero(bandValuesA[index]);
        float difference = mulF(
            subF(firstLog, secondLog),
            constant(data, PamStereoSelectionFloatConstant::PairedNoiseScale));
        difference = absoluteAfterDoubleMask(difference, data);
        const float exponent = EvaluatePamNormalExpSelectorZero(
            mulF(difference, constant(data, PamStereoSelectionFloatConstant::PairedSmoothScale)));
        const float maximum = constant(data, PamStereoSelectionFloatConstant::CurveMaximum);
        const float ratio = divF(maximum, addF(exponent, maximum));
        const float centered = subF(
            ratio, constant(data, PamStereoSelectionFloatConstant::PairedNoiseOffset));
        correlationValues[index] = addF(centered, centered);
    }

    float* const firstMatrix = loadValue<float*>(decisionContextB, 0);
    float* const secondMatrix = loadValue<float*>(decisionContextB, 2 * sizeof(void*));
    float* const firstAdjusted = bandValuesA;
    float* const secondAdjusted = bandValuesB;
    float* const outputA = static_cast<float*>(candidateValuesA);
    float* const outputB = static_cast<float*>(candidateValuesB);
    for (std::int32_t index = 0; index < count; ++index) {
        const float coordinate = thresholdTable[index];
        const float rangeLower = constant(data, PamStereoSelectionFloatConstant::PairedNoiseFloor);
        const float rangeUpper = constant(data, PamStereoSelectionFloatConstant::PairedNoiseUpper);
        const float rangeScale = constant(data, PamStereoSelectionFloatConstant::PairedNoiseLower);
        float adjusted = constant(data, PamStereoSelectionFloatConstant::CurveMaximum);
        if (rangeLower <= coordinate && coordinate <= rangeUpper) {
            adjusted = subF(
                constant(data, PamStereoSelectionFloatConstant::CurveMaximum),
                divF(mulF(subF(coordinate, rangeLower), 0.0f), rangeScale));
        }

        interpolatePsychoacousticCurve(
            firstAdjusted + index, secondAdjusted + index, coordinate, bindings);
        const float contextMetric = channelMetric[index];
        const float correlation = correlationValues[index];
        interpolateStereoPlanes(
            firstAdjusted[index], secondAdjusted[index],
            outputA + index, outputB + index,
            probabilityValues[index], correlation,
            firstMatrix, secondMatrix,
            contextMetric, adjusted, bindings);
        smoothStereoPlanes(firstAdjusted + index, secondAdjusted + index,
                           probabilityValues[index], adjusted, bindings);
    }

    const std::int32_t completed = count;
    for (std::int32_t index = completed; index < bandCount; ++index) {
        const float first = bandValuesA[index];
        const float second = bandValuesB[index];
        const float minimum = second <= first ? second : first;
        outputA[index] = minimum;
        outputB[index] = minimum;
    }
    return nullptr;
}

void* analyzeShortWindow(float* bandValuesA,
                         float* bandValuesB,
                         void* candidateValuesA,
                         void* candidateValuesB,
                         void* bandContextB,
                         void* pairedContextB,
                         void* decisionContextB,
                         const std::uint32_t bandCount,
                         const std::int32_t rowStride,
                         const std::uint32_t rowCount,
                         std::int32_t* rowMetadata,
                         std::int32_t* sampleOffsets,
                         const float* thresholdTable,
                         void* decisionContextA,
                         const PamStereoSelectionBindings& bindings)
{
    const PamStereoSelectionStaticData& data = *bindings.staticData;
    const float requestedCount = static_cast<float>(bandCount);
    const float thresholdLimit = thresholdTable[0x3c4 / sizeof(float)];
    const float limitedCount = thresholdLimit <= requestedCount
                                   ? thresholdLimit
                                   : requestedCount;
    const std::int32_t count = detail::TruncateFloatToInt32(limitedCount);
    std::int32_t groupSizes[16]{};
    float pairScores[16]{};
    float historyValues[128]{};
    float transformedValues[128]{};
    const std::int32_t divisor = rowMetadata[0];

    for (std::uint32_t index = 0; index <= bandCount; ++index)
        groupSizes[index] = sampleOffsets[index] / divisor;

    const auto* const bandChannelSlots = static_cast<float* const*>(bandContextB);
    const auto* const pairedChannelSlots = static_cast<float* const*>(pairedContextB);
    std::size_t firstWindow = 0;
    for (std::uint32_t row = 0; row < rowCount; ++row) {
        for (std::uint32_t index = 0; index < static_cast<std::uint32_t>(count); index += 2)
            pairScores[index] = 0.0f;

        const std::int32_t channelCount = rowMetadata[row];
        for (std::int32_t channel = 0; channel < channelCount; ++channel) {
            const std::size_t slot = firstWindow + static_cast<std::size_t>(channel);
            const float* const samplesA = static_cast<const float*>(bandChannelSlots[slot]);
            const float* const samplesB = static_cast<const float*>(pairedChannelSlots[slot]);
            for (std::uint32_t index = 0; index < static_cast<std::uint32_t>(count); index += 2) {
                const std::uint32_t nextIndex = index + 2;
                const std::uint32_t endIndex = nextIndex <= bandCount ? nextIndex : bandCount;
                const float score = normalizedCorrelation(
                    samplesA, samplesB, groupSizes[index], groupSizes[endIndex], bindings);
                pairScores[index] = addF(score, pairScores[index]);
            }
        }

        if (channelCount > 0) {
            const float scale = divF(
                constant(data, PamStereoSelectionFloatConstant::CurveMaximum),
                static_cast<float>(channelCount));
            for (std::uint32_t index = 0; index < static_cast<std::uint32_t>(count); index += 2) {
                float correlation = mulF(scale, pairScores[index]);
                const float floor = constant(data, PamStereoSelectionFloatConstant::PairedSmoothFloor);
                if (floor <= correlation) {
                    if (constant(data, PamStereoSelectionFloatConstant::CurveMaximum) < correlation)
                        correlation = constant(data, PamStereoSelectionFloatConstant::CurveMaximum);
                } else {
                    correlation = floor;
                }

                const float powered = EvaluatePamFloatPowerSelectorZero(
                    subF(constant(data, PamStereoSelectionFloatConstant::PairedSmoothLimit),
                         correlation),
                    constant(data, PamStereoSelectionFloatConstant::PairedVarianceScale));
                float shaped = mulF(
                    subF(powered,
                         constant(data, PamStereoSelectionFloatConstant::PairedExponentScale)),
                    constant(data, PamStereoSelectionFloatConstant::PairedExponentBias));
                if (!(0.0f <= shaped))
                    shaped = 0.0f;
                shaped = subF(
                    mulF(shaped,
                         constant(data, PamStereoSelectionFloatConstant::PairedExponentOffset)),
                    constant(data, PamStereoSelectionFloatConstant::PairedSmoothBias));
                if (!(0.0f <= shaped))
                    shaped = 0.0f;
                if (constant(data, PamStereoSelectionFloatConstant::CurveMaximum) <= shaped)
                    shaped = constant(data, PamStereoSelectionFloatConstant::CurveMaximum);
                const std::size_t offset = static_cast<std::size_t>(row) * 16 + index;
                historyValues[offset] = shaped;
                historyValues[offset + 1] = shaped;
            }
        }
        // 40D840 advances its input pointer table by the group's window count,
        // independently of the row stride used by the band-value arrays below.
        firstWindow += static_cast<std::size_t>(channelCount);
    }

    for (std::uint32_t row = 0; row < rowCount; ++row) {
        const std::size_t rowOffset = static_cast<std::size_t>(row) * 16;
        const std::size_t bandOffset = static_cast<std::size_t>(row) *
                                       static_cast<std::size_t>(rowStride);
        for (std::int32_t index = 0; index < count; ++index) {
            const float logA = EvaluatePamPositiveFloatLogSelectorZero(
                bandValuesA[bandOffset + static_cast<std::size_t>(index)]);
            const float logB = EvaluatePamPositiveFloatLogSelectorZero(
                bandValuesB[bandOffset + static_cast<std::size_t>(index)]);
            float difference = mulF(
                subF(logA, logB),
                constant(data, PamStereoSelectionFloatConstant::PairedNoiseScale));
            difference = absoluteAfterDoubleMask(difference, data);
            const float exponent = EvaluatePamNormalExpSelectorZero(
                mulF(difference,
                     constant(data, PamStereoSelectionFloatConstant::PairedSmoothScale)));
            const float maximum = constant(data, PamStereoSelectionFloatConstant::CurveMaximum);
            const float ratio = divF(maximum, addF(exponent, maximum));
            const float centered = subF(
                ratio, constant(data, PamStereoSelectionFloatConstant::PairedNoiseOffset));
            transformedValues[rowOffset + static_cast<std::size_t>(index)] =
                addF(centered, centered);
        }
    }

    float* const firstMatrix = loadValue<float*>(decisionContextA, sizeof(void*));
    float* const secondMatrix = loadValue<float*>(decisionContextA, 3 * sizeof(void*));
    const float* const contextMetrics = static_cast<const float*>(decisionContextB);
    float* const candidateA = static_cast<float*>(candidateValuesA);
    float* const candidateB = static_cast<float*>(candidateValuesB);

    for (std::uint32_t row = 0; row < rowCount; ++row) {
        const std::size_t rowOffset = static_cast<std::size_t>(row) * 16;
        const std::size_t bandOffset = static_cast<std::size_t>(row) *
                                       static_cast<std::size_t>(rowStride);
        for (std::int32_t index = 0; index < count; ++index) {
            const std::size_t localIndex = rowOffset + static_cast<std::size_t>(index);
            const std::size_t stateIndex = bandOffset + static_cast<std::size_t>(index);
            const float coordinate = thresholdTable[index];
            const float lower = constant(data, PamStereoSelectionFloatConstant::PairedNoiseFloor);
            const float upper = constant(data, PamStereoSelectionFloatConstant::PairedNoiseUpper);
            float adjusted = constant(data, PamStereoSelectionFloatConstant::CurveMaximum);
            if (lower <= coordinate && coordinate <= upper) {
                adjusted = subF(
                    constant(data, PamStereoSelectionFloatConstant::CurveMaximum),
                    divF(mulF(subF(coordinate, lower), 0.0f),
                         constant(data, PamStereoSelectionFloatConstant::PairedNoiseLower)));
            }

            interpolatePsychoacousticCurve(
                bandValuesA + stateIndex, bandValuesB + stateIndex,
                thresholdTable[0x1e0 / sizeof(float) + index], bindings);
            const float score = transformedValues[localIndex];
            const float contextMetric = contextMetrics[index];
            const float history = historyValues[localIndex];
            interpolateStereoPlanes(
                bandValuesA[stateIndex], bandValuesB[stateIndex],
                candidateA + stateIndex, candidateB + stateIndex,
                history, score, firstMatrix, secondMatrix,
                contextMetric, adjusted, bindings);
            smoothStereoPlanes(
                bandValuesA + stateIndex, bandValuesB + stateIndex,
                history, adjusted, bindings);
        }

        for (std::uint32_t index = static_cast<std::uint32_t>(count);
             index < bandCount; ++index) {
            const std::size_t stateIndex = bandOffset + index;
            const float first = bandValuesA[stateIndex];
            const float second = bandValuesB[stateIndex];
            const float minimum = second <= first ? second : first;
            candidateA[stateIndex] = minimum;
        }
    }

    return nullptr;
}

}  // namespace

}  // namespace catb::aac::recovered
