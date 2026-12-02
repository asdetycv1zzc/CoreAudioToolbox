#include "psychoacoustic_parameters.h"

#include "native_tables.h"
#include "pam_kernels.h"
#include "detail/portable_numeric.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <new>
#include <type_traits>
// #include <xmmintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(int) == 4);
static_assert(sizeof(float) == 4);
static_assert(sizeof(double) == 8);
static_assert(sizeof(PamModelTuningRecord) == 0x38);
static_assert(sizeof(PamModelFrequencyChoice) == 0x10);
static_assert(sizeof(PamModelRawCoefficientRow) == 0x18);
static_assert(sizeof(PamModelModeCoefficientRow) == 0x18);
static_assert(sizeof(PamModelClassCurveRow) == 0x1c);
static_assert(sizeof(PamModelScaleFrequencyRecord) == 0x10);

struct PamModelState {
    int* lines;
    int* bandBounds;
    int* sfbBounds;
    int* bandEdges;
    int* sfbEdges;
    int lineCount;
    int bandCount;
    int sfbCount;
    unsigned char padding_034[4];
    float* centers;
    float* lineWidth;
    float* spreadWeight;
    float* lineRatio;
    float* lineLog;
    float* slope;
    float* sfbWidthLog;
    float* sfbEdgeLog;
    float* bandEdgeLog;
    float bandBaseScale;
    unsigned char padding_084[4];
    int* lowerCount;
    int* upperCount;
    float* spreadInv;
    float* bandCurve;
    float* sfbCurve;
    float* bandCurve2;
    float* sfbCurve2;
    float* lineCurve;
    float* lineLogA;
    float* lineExpA;
    float* lowerExp;
    float* upperExp;
    float* slopeScale0;
    float* slopeScale1;
    float* slopeScale2;
    float* slopeScale3;
    int* windowLength;
    int modeFlag;
    unsigned char padding_114[4];
    float* lineCurve2;
    unsigned char padding_120[8];
    float classScale;
    float energyScale;
    float rampScale;
    float historyBlend;
    float historyCoefficients[6];
    int bandIndex0;
    int bandIndex1;
    float modeCoefficients[2];
    float halfScale;
    int firstSpanCount;
    int secondSpanCount;
    float firstSpanInverse;
    float secondSpanInverse;
    unsigned char padding_174[4];
    float* sfbCurve3;
    float* bandCurve3;
    int tableCount;
    unsigned char padding_18c[4];
    void* tablePtr;
    std::uint32_t scaleCurveEnabled;
    float tailModeCoefficients[2];
    float field1a4;
    float field1a8;
    int lowerClass;
    int upperClass;
    std::uint32_t tuningWord1b4;
    void* workspace;
    AnalysisInputConfiguration* output;
};

static_assert(offsetof(PamModelState, lines) == 0x00);
static_assert(offsetof(PamModelState, lineCount) == 0x28);
static_assert(offsetof(PamModelState, centers) == 0x38);
static_assert(offsetof(PamModelState, lowerCount) == 0x88);
static_assert(offsetof(PamModelState, lineCurve2) == 0x118);
static_assert(offsetof(PamModelState, energyScale) == 0x12c);
static_assert(offsetof(PamModelState, bandIndex0) == 0x150);
static_assert(offsetof(PamModelState, halfScale) == 0x160);
static_assert(offsetof(PamModelState, tablePtr) == 0x190);
static_assert(offsetof(PamModelState, field1a4) == 0x1a4);
static_assert(offsetof(PamModelState, bandBaseScale) == 0x80);
static_assert(offsetof(PamModelState, classScale) == 0x128);
static_assert(offsetof(PamModelState, rampScale) == 0x130);
static_assert(offsetof(PamModelState, historyBlend) == 0x134);
static_assert(offsetof(PamModelState, historyCoefficients) == 0x138);
static_assert(offsetof(PamModelState, firstSpanCount) == 0x164);
static_assert(offsetof(PamModelState, firstSpanInverse) == 0x16c);
static_assert(offsetof(PamModelState, scaleCurveEnabled) == 0x198);
static_assert(offsetof(PamModelState, lowerClass) == 0x1ac);
static_assert(offsetof(PamModelState, upperClass) == 0x1b0);
static_assert(offsetof(PamModelState, tuningWord1b4) == 0x1b4);
static_assert(offsetof(PamModelState, workspace) == 0x1b8);
static_assert(offsetof(PamModelState, output) == 0x1c0);
static_assert(sizeof(PamModelState) == 0x1c8);
static_assert(sizeof(PamModelScaleFrequencyRecord) == 0x10);
static_assert(sizeof(AnalysisInputConfiguration) == 0x40);

constexpr std::uintptr_t kFloatClusterAddress = 0x18063ae2cULL;
constexpr char kPamSourceFile[] =
    "d:\\bwa\\c21549c5-e2f3-0\\coreaudiowin-50.3\\srcroot\\source\\audiocodecs"
    "\\source\\audiocodecs\\codecs\\mpeg4\\aacencoder\\paminit.c";

std::int32_t signed32(std::uint32_t bits)
{
    const std::int64_t value = static_cast<std::int64_t>(bits);
    return static_cast<std::int32_t>(bits <= 0x7fffffffu ? value : value - 0x100000000LL);
}

std::int32_t add32(std::int32_t first, std::int32_t second)
{
    return signed32(static_cast<std::uint32_t>(first) + static_cast<std::uint32_t>(second));
}

std::int32_t subtract32(std::int32_t first, std::int32_t second)
{
    return signed32(static_cast<std::uint32_t>(first) - static_cast<std::uint32_t>(second));
}

std::int32_t multiply32(std::int32_t first, std::int32_t second)
{
    return signed32(static_cast<std::uint32_t>(first) * static_cast<std::uint32_t>(second));
}

#if 0  // Retained original scalar SSE conversions, arithmetic, and comparisons.
float fromInt(std::int32_t value)
{ return _mm_cvtss_f32(_mm_cvtepi32_ps(_mm_cvtsi32_si128(value))); }
float fromDouble(double value)
{ return _mm_cvtss_f32(_mm_cvtsd_ss(_mm_setzero_ps(), _mm_set_sd(value))); }
double toDouble(float value)
{ return _mm_cvtsd_f64(_mm_cvtss_sd(_mm_setzero_pd(), _mm_set_ss(value))); }
float addFloat(float first, float second)
{ return _mm_cvtss_f32(_mm_add_ss(_mm_set_ss(first), _mm_set_ss(second))); }
float subtractFloat(float first, float second)
{ return _mm_cvtss_f32(_mm_sub_ss(_mm_set_ss(first), _mm_set_ss(second))); }
float multiplyFloat(float first, float second)
{ return _mm_cvtss_f32(_mm_mul_ss(_mm_set_ss(first), _mm_set_ss(second))); }
float divideFloat(float first, float second)
{ return _mm_cvtss_f32(_mm_div_ss(_mm_set_ss(first), _mm_set_ss(second))); }
double addDouble(double first, double second)
{ return _mm_cvtsd_f64(_mm_add_sd(_mm_set_sd(first), _mm_set_sd(second))); }
double divideDouble(double first, double second)
{ return _mm_cvtsd_f64(_mm_div_sd(_mm_set_sd(first), _mm_set_sd(second))); }
bool greater(float first, float second)
{ return _mm_comigt_ss(_mm_set_ss(first), _mm_set_ss(second)) != 0; }
bool greaterEqual(float first, float second)
{ return _mm_comige_ss(_mm_set_ss(first), _mm_set_ss(second)) != 0; }
std::int32_t truncateFloat(float value)
{ return _mm_cvttss_si32(_mm_set_ss(value)); }
#endif

float fromInt(std::int32_t value)
{
    return static_cast<float>(value);
}

float fromDouble(double value)
{
    return static_cast<float>(value);
}

double toDouble(float value)
{
    return static_cast<double>(value);
}

float addFloat(float first, float second)
{
    return detail::AddFloat32(first, second);
}

float subtractFloat(float first, float second)
{
    return detail::SubtractFloat32(first, second);
}

float multiplyFloat(float first, float second)
{
    return detail::MultiplyFloat32(first, second);
}

float divideFloat(float first, float second)
{
    return detail::DivideFloat32(first, second);
}

double addDouble(double first, double second)
{
    return detail::AddFloat64(first, second);
}

double divideDouble(double first, double second)
{
    return detail::DivideFloat64(first, second);
}

bool greater(float first, float second)
{
    return first > second;
}

bool greaterEqual(float first, float second)
{
    return first >= second;
}

std::int32_t truncateFloat(float value)
{
    return detail::TruncateFloatToInt32(value);
}

float floatFromBits(std::uint32_t bits)
{
    float value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

float capturedFloat(const PamModelNativeData& data, std::uintptr_t address)
{
    const std::size_t index = static_cast<std::size_t>((address - kFloatClusterAddress) / 4);
    return floatFromBits(data.floatWords63AE2C[index]);
}

double capturedDouble(const PamModelNativeData& data, std::uintptr_t address)
{
    const std::size_t index = static_cast<std::size_t>((address - kFloatClusterAddress) / 4);
    const std::uint64_t bits = static_cast<std::uint64_t>(data.floatWords63AE2C[index]) |
        (static_cast<std::uint64_t>(data.floatWords63AE2C[index + 1]) << 32);
    double value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

void* makeAllocationError(
    const PamModelInitializationServices& services, int line, void* error)
{
    return services.wrapAllocationError(
        kPamSourceFile, line, nullptr, error);
}

void* makeUnsupportedInputError(
    const PamModelInitializationServices& services, int line)
{
    return services.createError(
        kPamSourceFile, line, nullptr, "Sampling rate not supported");
}

void ApplyPamTuningCurve(
    float baseScale,
    float modelScale,
    float selectedScale,
    const float* values,
    const float* input,
    int count,
    const float* knots,
    float* output)
{
    float offset = addFloat(addFloat(baseScale, selectedScale), modelScale);
    const auto advances = [](float sample, float upper) {
        return greaterEqual(sample, upper);
    };
    const auto interpolate = [&](float sample, std::uint64_t segment, int order) {
        const float upper = knots[segment + 1];
        const float lower = knots[segment];
        float firstDistance;
        float secondDistance;
        float firstTerm;
        float secondTerm;
        float width;
        if (order == 2) {
            secondDistance = subtractFloat(upper, sample);
            firstDistance = subtractFloat(sample, lower);
            secondTerm = multiplyFloat(secondDistance, values[segment]);
            firstTerm = multiplyFloat(firstDistance, values[segment + 1]);
            const float numerator = addFloat(firstTerm, secondTerm);
            width = subtractFloat(upper, lower);
            return addFloat(divideFloat(numerator, width), offset);
        }
        firstDistance = subtractFloat(sample, lower);
        secondDistance = subtractFloat(upper, sample);
        firstTerm = multiplyFloat(firstDistance, values[segment + 1]);
        secondTerm = multiplyFloat(secondDistance, values[segment]);
        const float numerator = addFloat(firstTerm, secondTerm);
        width = subtractFloat(upper, lower);
        return addFloat(divideFloat(numerator, width), offset);
    };

    std::uint32_t segment32 = 0;
    std::uint64_t segment64 = 0;
    std::uint32_t completed = 0;
    std::uint64_t index = 0;
    if (count >= 4) {
        std::uint64_t groups = ((static_cast<std::uint32_t>(count) - 4u) >> 2) + 1u;
        completed = static_cast<std::uint32_t>(groups) * 4u;
        do {
            const float first = input[index];
            const bool advanceFirst = advances(first, knots[segment64 + 1]);
            segment64 += static_cast<std::uint32_t>(advanceFirst);
            segment32 += static_cast<std::uint32_t>(advanceFirst);
            output[index] = interpolate(first, segment64, 0);

            const float second = input[index + 1];
            const bool advanceSecond = advances(second, knots[segment64 + 1]);
            segment64 += static_cast<std::uint32_t>(advanceSecond);
            segment32 += static_cast<std::uint32_t>(advanceSecond);
            output[index + 1] = interpolate(second, segment64, 0);

            const float third = input[index + 2];
            const bool advanceThird = advances(third, knots[segment64 + 1]);
            segment64 += static_cast<std::uint32_t>(advanceThird);
            segment32 += static_cast<std::uint32_t>(advanceThird);
            output[index + 2] = interpolate(third, segment64, 2);

            const float fourth = input[index + 3];
            const bool advanceFourth = advances(fourth, knots[segment64 + 1]);
            segment64 += static_cast<std::uint32_t>(advanceFourth);
            segment32 += static_cast<std::uint32_t>(advanceFourth);
            output[index + 3] = interpolate(fourth, segment64, 3);
            index += 4;
        } while (--groups != 0);
    }
    if (static_cast<int>(completed) < count) {
        std::uint64_t remaining = static_cast<std::uint32_t>(count) - completed;
        segment64 = static_cast<std::uint64_t>(
            static_cast<std::int64_t>(static_cast<std::int32_t>(segment32)));
        do {
            const float sample = input[index];
            const float previousUpper = knots[segment64 + 1];
            const bool advance64 = advances(sample, previousUpper);
            segment64 += static_cast<std::uint32_t>(advance64);
            output[index] = interpolate(sample, segment64, 3);
            ++index;
            const bool advance32 = advances(sample, previousUpper);
            segment32 += static_cast<std::uint32_t>(advance32);
        } while (--remaining != 0);
    }
}

int MapPamClass(
    const PamModelStaticTables& tables, int rowClass, int columnClass)
{
    const std::size_t index = static_cast<std::size_t>(rowClass) * tables.classMapColumns +
                              static_cast<std::size_t>(columnClass);
    const std::uint8_t difference = static_cast<std::uint8_t>(tables.classMap[index] - 8u);
    return (difference & 0x80u) == 0 ? static_cast<std::int8_t>(difference) : 0;
}

int ClassifyPamFrequency(float sampleRate, const PamModelStaticTables& tables)
{
    int result = 0;
    const int integralRate = truncateFloat(sampleRate);
    if (8000 < integralRate) {
        std::size_t index = 1;
        do {
            if (index > 11)
                break;
            ++index;
            ++result;
        } while (tables.nativeData.frequencyClassBoundaries[index] < integralRate);
        if (result > 0) {
            const int lower = tables.nativeData.frequencyClassBoundaries[
                static_cast<std::size_t>(result)];
            const int upper = tables.nativeData.frequencyClassBoundaries[
                static_cast<std::size_t>(result + 1)];
            const float midpoint = multiplyFloat(
                fromInt(add32(lower, upper)), tables.nativeData.floatValue636920);
            if (sampleRate < midpoint)
                --result;
        }
    }
    return result;
}

void InitializePamClassBounds(
    PamModelState* state,
    int bitRate,
    float sampleRate,
    const PamModelInitializationServices& services)
{
    float classScale;
    int requestedClass;
    ComputePamScaleAndClass(bitRate, -4, 4, 0, &classScale, &requestedClass);
    state->classScale = classScale;

    const int frequencyClass = ClassifyPamFrequency(sampleRate, services.tables);
    const int rowClass = requestedClass > 29 ? 29 : requestedClass;
    const int columnClass = frequencyClass > 11 ? 11 : frequencyClass;
    int mappedClass = MapPamClass(services.tables, rowClass, columnClass);
    mappedClass = static_cast<int>(services.tables.nativeData.classBiases637DB8[frequencyClass]) -
                  mappedClass - 8;
    if (mappedClass < -4)
        mappedClass = -4;
    state->lowerClass = mappedClass;

    int upperClass = 29 - requestedClass;
    if (upperClass > 4)
        upperClass = 4;
    state->upperClass = upperClass;
}

bool lessEqual(float first, float second);

void InitializePamTuningTail(
    AnalysisInputConfiguration* output,
    float sampleRate,
    int bitRate,
    const PamModelInitializationServices& services);

float ComputePamOutputScale(
    int bitRate,
    std::uint64_t reservedOption,
    float sampleRate,
    float convertedRate,
    int channelCount,
    float stateScale,
    int field118Value,
    int field110Value,
    std::uint8_t profileFlag,
    std::uint8_t byteOption,
    const PamModelInitializationServices& services)
{
    const PamModelStaticTables& tables = services.tables;
    const PamModelNativeData& native = tables.nativeData;
    const std::uint32_t bitrate = static_cast<std::uint32_t>(bitRate);
    const int reserved = signed32(static_cast<std::uint32_t>(reservedOption));
    const std::uint8_t optionByte = static_cast<std::uint8_t>(field118Value);
    const float unit = native.floatValue635B7C;
    const float half = native.floatValue636920;
    const float lowRate = capturedFloat(native, 0x18063aef8ULL);
    const float rate10 = capturedFloat(native, 0x18063af10ULL);
    const float rate14 = capturedFloat(native, 0x18063af14ULL);
    const float rate20 = capturedFloat(native, 0x18063af20ULL);
    const float rate28 = capturedFloat(native, 0x18063af28ULL);
    const float rate38 = capturedFloat(native, 0x18063af38ULL);
    const float rate04 = capturedFloat(native, 0x18063af04ULL);
    const float rate3c = capturedFloat(native, 0x18063af3cULL);
    const float rate24 = capturedFloat(native, 0x18063af24ULL);
    const float rate30 = capturedFloat(native, 0x18063af30ULL);
    const float rate34 = capturedFloat(native, 0x18063af34ULL);
    const float rate50 = capturedFloat(native, 0x18063af50ULL);
    const float rate54 = capturedFloat(native, 0x18063af54ULL);
    const float rate08 = capturedFloat(native, 0x18063af08ULL);
    const float lowRatio = capturedFloat(native, 0x18063ae98ULL);
    const float coefficient34 = capturedFloat(native, 0x18063ae34ULL);
    const float coefficient38 = capturedFloat(native, 0x18063ae38ULL);
    const float coefficient3c = capturedFloat(native, 0x18063ae3cULL);
    const float coefficient44 = capturedFloat(native, 0x18063ae44ULL);
    const float coefficient50 = capturedFloat(native, 0x18063ae50ULL);
    const float coefficient58 = capturedFloat(native, 0x18063ae58ULL);
    const float coefficient64 = capturedFloat(native, 0x18063ae64ULL);
    const float coefficient70 = capturedFloat(native, 0x18063ae70ULL);
    const float coefficient74 = capturedFloat(native, 0x18063ae74ULL);
    const float coefficient78 = capturedFloat(native, 0x18063ae78ULL);
    const float coefficient7c = capturedFloat(native, 0x18063ae7cULL);
    const float coefficient80 = capturedFloat(native, 0x18063ae80ULL);
    const float coefficient84 = capturedFloat(native, 0x18063ae84ULL);
    const float coefficient88 = capturedFloat(native, 0x18063ae88ULL);
    const float coefficient9c = capturedFloat(native, 0x18063ae9cULL);
    const float coefficienta0 = capturedFloat(native, 0x18063aea0ULL);
    const float coefficienta4 = capturedFloat(native, 0x18063aea4ULL);
    const float coefficientac = capturedFloat(native, 0x18063aeacULL);
    const float coefficientb0 = capturedFloat(native, 0x18063aeb0ULL);
    const PamModelScaleFrequencyRecord* choice = &tables.scaleChoices[0];
    for (std::size_t i = 0; i < tables.scaleChoiceCount; ++i) {
        choice = &tables.scaleChoices[i];
        if (sampleRate <= choice->threshold)
            break;
    }
    const float* const field04 = &choice->field04;
    const float* const field08 = &choice->field08;
    const float* const field0C = &choice->field0C;

    float fVar1 = 0.0f;
    float fVar2 = unit;
    float fVar9 = 0.0f;
    float fVar10 = 0.0f;
    float fVar11 = 0.0f;
    float fVar12 = 0.0f;
    float fVar13 = 0.0f;
    bool bVar8 = false;
    const bool signedBelow32 = subtract32(field110Value, 0x20) < 0;
    const bool signedOverflow32 =
        (((static_cast<std::uint32_t>(field110Value) ^ 0x20u) &
          (static_cast<std::uint32_t>(field110Value) ^
           static_cast<std::uint32_t>(subtract32(field110Value, 0x20)))) & 0x80000000u) != 0;

    if (profileFlag == 0) {
        if (byteOption == 0)
            goto pam_10fe;
        if (((optionByte & 5u) == 0) || (rate20 <= sampleRate)) {
            if (sampleRate <= rate38) {
                if ((sampleRate <= rate10) || (rate20 <= sampleRate)) {
                    if ((lowRate < sampleRate) && (sampleRate < rate04)) {
                        fVar13 = coefficient64;
                        if (bitrate < 0x4e21u)
                            fVar13 = native.floatValue6372B4;
                    }
                } else {
                    fVar13 = capturedFloat(native, 0x18063af68ULL);
                    if (28000u < bitrate) {
                        fVar13 = native.floatValue6374E8;
                        if (bitrate < 0x9c41u)
                            fVar13 = half;
                    }
                }
            } else {
                fVar13 = subtractFloat(unit, divideFloat(fromInt(bitRate), rate54));
                fVar13 = addFloat(fVar13, fVar13);
                if (0.0f <= fVar13)
                    fVar12 = fVar13;
                fVar13 = subtractFloat(capturedFloat(native, 0x18063af68ULL), fVar12);
                if (2 < channelCount)
                    fVar13 = addFloat(fVar13, capturedFloat(native, 0x18063af68ULL));
            }
            bVar8 = signedBelow32;
            if (field110Value == 0x20) {
                if ((sampleRate <= rate10) || (rate20 <= sampleRate)) {
                    if ((lowRate < sampleRate) && (sampleRate < rate04))
                        fVar13 = addFloat(fVar13, native.floatValue6374B8);
                } else {
                    fVar13 = addFloat(fVar13, coefficient34);
                }
                goto pam_111a;
            }
            goto pam_1101;
        }

        if (sampleRate <= rate10) {
            if ((lowRate < sampleRate) && (sampleRate < rate04)) {
                fVar13 = coefficient58;
                if (bitrate != 16000u) {
                    fVar13 = half;
                    if (bitrate != 14000u) {
                        fVar13 = coefficient7c;
                        if (bitrate < 0x2ee1u)
                            fVar13 = capturedFloat(native, 0x18063af68ULL);
                    }
                }
                if ((1 < channelCount) && (27999u < bitrate))
                    fVar13 = addFloat(fVar13, capturedFloat(native, 0x18063af70ULL));
            }
        } else {
            fVar13 = coefficient80;
            if (bitrate != 28000u) {
                fVar13 = coefficient78;
                if (bitrate != 24000u) {
                    fVar13 = coefficient70;
                    if (bitrate != 20000u) {
                        fVar13 = coefficient88;
                        if (bitrate < 0x4651u)
                            fVar13 = coefficient50;
                    }
                }
            }
            if (1 < channelCount) {
                if (bitrate >= 28000u)
                    fVar13 = addFloat(fVar13, capturedFloat(native, 0x18063af6cULL));
                else if (bitrate < 0x4651u)
                    fVar13 = addFloat(fVar13, half);
            }
        }
        bVar8 = signedBelow32;
        if (field110Value != 0x20)
            goto pam_1101;
        if (sampleRate <= rate10) {
            if ((lowRate < sampleRate) && (sampleRate < rate04))
                fVar13 = addFloat(fVar13, coefficient3c);
        } else {
            fVar13 = addFloat(fVar13, unit);
        }
    } else {
        if (field110Value == 0x20)
            fVar13 = *field04;
        if (byteOption == 0) {
            if (2 < channelCount)
                fVar13 = addFloat(fVar13, capturedFloat(native, 0x18063af74ULL));
        } else if (truncateFloat(addFloat(divideFloat(convertedRate, sampleRate), half)) != 1) {
            if (channelCount < 3)
                fVar13 = addFloat(fVar13, half);
            if (sampleRate <= rate10) {
                if (sampleRate <= lowRate)
                    goto pam_10fe;
                fVar11 = multiplyFloat(
                    subtractFloat(unit, divideFloat(fromInt(bitRate), rate08)), lowRatio);
                fVar9 = 0.0f;
                if (0.0f <= fVar11)
                    fVar9 = fVar11;
                fVar13 = subtractFloat(fVar13, fVar9);
                bVar8 = signedBelow32;
                if (field110Value != 0x20)
                    goto pam_1101;
                fVar9 = multiplyFloat(
                    subtractFloat(unit, divideFloat(fromInt(bitRate), rate24)), coefficientac);
                if (0.0f <= fVar9)
                    fVar12 = fVar9;
                fVar13 = subtractFloat(fVar13, fVar12);
            } else {
                fVar9 = fromInt(bitRate);
                if (channelCount < 2) {
                    fVar10 = multiplyFloat(
                        subtractFloat(unit, divideFloat(fVar9, rate54)), coefficienta4);
                    fVar11 = coefficient84;
                } else {
                    fVar10 = multiplyFloat(
                        subtractFloat(unit, divideFloat(fVar9, rate34)), coefficientb0);
                    fVar11 = lowRatio;
                }
                fVar1 = 0.0f;
                if (0.0f <= fVar10)
                    fVar1 = fVar10;
                fVar13 = subtractFloat(addFloat(fVar13, fVar11), fVar1);
                bVar8 = signedBelow32;
                if (field110Value != 0x20)
                    goto pam_1101;
                fVar9 = multiplyFloat(
                    subtractFloat(unit, divideFloat(fVar9, rate50)), floatFromBits(0x41200000u));
                if (0.0f <= fVar9)
                    fVar12 = fVar9;
                fVar13 = subtractFloat(fVar13, fVar12);
            }
            goto pam_111a;
        } else {
            if (sampleRate <= rate38) {
                if (sampleRate <= rate28) {
                    if (sampleRate <= rate14) {
                        if (sampleRate <= rate10) {
                            fVar13 = addFloat(fVar13, half);
                            if (bitrate - 20000u < 0x1f41u)
                                fVar13 = addFloat(fVar13, native.floatValue6374C8);
                        } else {
                            fVar13 = addFloat(fVar13, coefficienta0);
                            if (bitrate < 64000u) {
                                fVar13 = addFloat(fVar13, unit);
                                if (bitrate == 28000u)
                                    fVar13 = addFloat(fVar13, capturedFloat(native, 0x18063af6cULL));
                                else if (bitrate == 24000u)
                                    fVar13 = addFloat(fVar13, capturedFloat(native, 0x18063af7cULL));
                                else if (bitrate == 20000u)
                                    fVar13 = addFloat(fVar13, capturedFloat(native, 0x18063af88ULL));
                                else if (bitrate < 0x4651u)
                                    fVar13 = addFloat(fVar13, capturedFloat(native, 0x18063af94ULL));
                            }
                        }
                    } else {
                        fVar13 = addFloat(fVar13, coefficient9c);
                        if (bitrate == 28000u)
                            fVar13 = addFloat(fVar13, capturedFloat(native, 0x18063af6cULL));
                        else if (bitrate == 24000u)
                            fVar13 = addFloat(fVar13, capturedFloat(native, 0x18063af7cULL));
                        else if (bitrate == 20000u)
                            fVar13 = addFloat(fVar13, capturedFloat(native, 0x18063af84ULL));
                        else if (bitrate < 0x4651u)
                            fVar13 = addFloat(fVar13, capturedFloat(native, 0x18063af8cULL));
                    }
                } else {
                    fVar9 = subtractFloat(
                        divideFloat(multiplyFloat(fromInt(bitRate), lowRatio), rate30), coefficient7c);
                    fVar12 = unit;
                    if (fVar9 <= unit)
                        fVar12 = fVar9;
                    fVar13 = addFloat(fVar13, subtractFloat(fVar12, coefficient34));
                }
            } else {
                fVar9 = subtractFloat(
                    divideFloat(multiplyFloat(fromInt(bitRate), lowRatio), rate50), coefficient7c);
                fVar12 = unit;
                if (fVar9 <= unit)
                    fVar12 = fVar9;
                fVar13 = addFloat(fVar13, subtractFloat(fVar12, unit));
            }
            if (reserved < 0)
                fVar13 = addFloat(fVar13,
                    multiplyFloat(fromInt(reserved), coefficient7c));
        }
    }

pam_10fe:
    bVar8 = signedBelow32;
pam_1101:
    if ((field110Value != 0x20) && (signedOverflow32 == bVar8) && (1 < channelCount))
        fVar13 = addFloat(fVar13, native.floatValue6374B8);
    if (field110Value != 0x20)
        goto pam_1510;
pam_111a:
    fVar13 = addFloat(fVar13, *field08);
    if (profileFlag == 0) {
        if (channelCount != 1)
            goto pam_1510;
        fVar12 = multiplyFloat(divideFloat(fromInt(bitRate), sampleRate), half);
        if (fVar12 <= unit) {
            fVar9 = services.power(fVar12, coefficient44);
            fVar12 = multiplyFloat(divideFloat(fVar9, fVar12), native.floatValue6374E4);
            fVar13 = addFloat(fVar13, fVar12);
        }
    } else {
        fVar12 = multiplyFloat(divideFloat(fromInt(bitRate), sampleRate), coefficient38);
        if (fVar12 < unit) {
            fVar9 = services.power(fVar12, native.floatValue6374C4);
            fVar12 = multiplyFloat(divideFloat(fVar9, fVar12), coefficient74);
            fVar13 = addFloat(fVar13, fVar12);
        }
    }
    if (sampleRate >= rate3c)
        fVar13 = addFloat(fVar13, native.floatValue6372B4);

pam_1510:
    float result = multiplyFloat(
        subtractFloat(fVar2, stateScale), *field0C);
    result = multiplyFloat(result, fromInt(bitRate));
    result = divideFloat(result, sampleRate);
    return addFloat(result, fVar13);
}

void InitializePamTuningParameters(
    float sampleRate,
    int bitRate,
    int optionBits,
    unsigned int profileValue,
    std::uint8_t byteOption,
    int channelCount,
    const std::uint32_t* tuningInput,
    PamModelState* state,
    const PamModelInitializationServices& services)
{
    const PamModelStaticTables& tables = services.tables;
    const PamModelNativeData& native = tables.nativeData;
    std::size_t choiceIndex = 0;
    while (choiceIndex < tables.tuningChoiceCount &&
           !greaterEqual(tables.tuningChoices[choiceIndex].threshold, sampleRate))
        ++choiceIndex;
    const PamModelTuningRecord* records = choiceIndex == tables.tuningChoiceCount
        ? tables.tuningChoices[tables.tuningChoiceCount - 1].records
        : tables.tuningChoices[choiceIndex].records;

    alignas(8) int outputClass;
    ComputePamScaleAndClass(
        bitRate,
        state->lowerClass,
        state->upperClass,
        static_cast<int>(*tuningInput),
        &state->classScale,
        &outputClass);
    const int frequencyClass = ClassifyPamFrequency(sampleRate, services.tables);
    const int rowClass = outputClass >= 30 ? 29 : outputClass;
    const int columnClass = frequencyClass >= 12 ? 11 : frequencyClass;
    const int mappedClass = MapPamClass(tables, rowClass, columnClass);

    int variantClass = mappedClass;
    state->bandBaseScale = 1.0f;
    if (byteOption != 0 &&
        (profileValue != 0 || (static_cast<std::uint32_t>(optionBits) & 5u) != 0)) {
        if (greater(capturedFloat(native, 0x18063af20ULL), sampleRate) && mappedClass < 4)
            variantClass = 4;
    }

    const float one = native.floatValue635B7C;
    const float halfRate = multiplyFloat(sampleRate, native.floatValue636920);
    const int coarseBandCount = state->lineCount;
    const float mathInput = addFloat(
        multiplyFloat(halfRate, capturedFloat(native, 0x18063ae2cULL)), one);

    const PamModelRawCoefficientRow& variantRow =
        tables.rawCoefficientRows[static_cast<std::size_t>(variantClass)];
    std::memcpy(state->historyCoefficients, variantRow.words, sizeof(variantRow.words));

    const PamModelModeCoefficientRow& modeRow =
        tables.modeCoefficientRows[static_cast<std::size_t>(mappedClass)];
    std::memcpy(state->modeCoefficients, modeRow.words, sizeof(state->modeCoefficients));
    std::memcpy(state->tailModeCoefficients, modeRow.words + 2,
                sizeof(state->tailModeCoefficients));

    const double widenedInput = toDouble(mathInput);
    const double mathResult = services.logarithm(widenedInput);
    const float denominator = multiplyFloat(
        fromDouble(mathResult), capturedFloat(native, 0x18063aec0ULL));
    const float spanRatioFloat = divideFloat(fromInt(coarseBandCount), denominator);
    const double spanRatio = static_cast<double>(spanRatioFloat);

    const double firstInput = detail::MultiplyFloat64(
        spanRatio, capturedDouble(native, 0x18063ae68ULL));
    const double firstResult = services.round(firstInput);
    const double secondInput = detail::MultiplyFloat64(
        spanRatio, capturedDouble(native, 0x18063ae60ULL));
    const float firstValue = fromDouble(firstResult);
    const int firstSpanCount = truncateFloat(addFloat(addFloat(firstValue, firstValue), one));
    const double secondResult = services.round(secondInput);
    const float secondValue = fromDouble(secondResult);
    const PamModelTuningRecord& selectedRecord =
        records[static_cast<std::size_t>(mappedClass)];

    const int secondSpanCount = truncateFloat(addFloat(addFloat(secondValue, secondValue), one));
    state->firstSpanCount = firstSpanCount;
    state->secondSpanCount = secondSpanCount;

    float selectedScale;
    if (profileValue != 0)
        selectedScale = channelCount == 1
            ? selectedRecord.profileNonzeroSingleChannel
            : selectedRecord.profileNonzeroOtherChannels;
    else
        selectedScale = channelCount == 1
            ? selectedRecord.profile0SingleChannel
            : selectedRecord.profile0OtherChannels;
    ApplyPamTuningCurve(
        state->classScale,
        state->energyScale,
        selectedScale,
        selectedRecord.curveValues,
        state->centers,
        coarseBandCount,
        tables.tuningCurveKnots,
        state->lineCurve2);

    state->rampScale = floatFromBits(selectedRecord.value30);
    state->tuningWord1b4 = selectedRecord.value34;
    const int initialRampCount = state->sfbCount;
    const int countMinusOne = signed32(static_cast<std::uint32_t>(initialRampCount) - 1u);
    const float firstInverse = divideFloat(one, fromInt(firstSpanCount));
    state->firstSpanInverse = firstInverse;
    const float secondInverse = divideFloat(one, fromInt(secondSpanCount));
    const float countMinusOneValue = fromInt(countMinusOne);
    state->secondSpanInverse = secondInverse;
    const float rampStep = divideFloat(modeRow.rampSpan, countMinusOneValue);

    if (initialRampCount > 0) {
        const float halfSpan = multiplyFloat(modeRow.rampSpan, native.floatValue636920);
        const float rampStart = subtractFloat(modeRow.rampCenter, halfSpan);
        std::uint32_t indexBits = 0;
        std::uint64_t byteOffset = 0;
        do {
            float* const ramp = state->sfbCurve3;
            const int signedIndex = static_cast<int>(indexBits);
            ++indexBits;
            const float value = addFloat(
                multiplyFloat(fromInt(signedIndex), rampStep), rampStart);
            ramp[byteOffset / sizeof(float)] = value;
            byteOffset += sizeof(float);
        } while (static_cast<int>(indexBits) < state->sfbCount);
    }
    InitializePamTuningTail(state->output, sampleRate, bitRate, services);
}

void InitializePamTuningTail(
    AnalysisInputConfiguration* output,
    float sampleRate,
    int bitRate,
    const PamModelInitializationServices& services)
{
    const PamModelStaticTables& tables = services.tables;
    const PamModelNativeData& native = tables.nativeData;
    int bitrateClass = 0;
    for (std::size_t i = 0; i < 8; ++i) {
        if (!(tables.auxiliaryBitrateThresholds[i] < bitRate))
            bitrateClass = static_cast<int>(i);
    }

    int sampleRateClass = 2;
    if (greater(sampleRate, native.floatValue63BFE4))
        sampleRateClass = lessEqual(sampleRate,
            capturedFloat(native, 0x18063af18ULL)) ? 1 : 0;
    const std::size_t recordIndex =
        static_cast<std::size_t>(bitrateClass * 3 + sampleRateClass);
    const std::size_t rateWordOffset = recordIndex * 5;
    const std::size_t scaleOffset = recordIndex * 4;
    const float rateProduct = multiplyFloat(
        sampleRate, capturedFloat(native, 0x18063ae98ULL));
    const float exponent = multiplyFloat(
        divideFloat(native.floatValue641844, rateProduct), native.floatValue641840);

    output->peakRatios[0] = floatFromBits(tables.auxiliaryRateWords[rateWordOffset]);
    output->peakRatios[1] = floatFromBits(tables.auxiliaryRateWords[rateWordOffset + 1]);
    output->peakRatios[2] = floatFromBits(tables.auxiliaryRateWords[rateWordOffset + 2]);
    output->peakRatios[3] = floatFromBits(tables.auxiliaryRateWords[rateWordOffset + 4]);
    output->envelopeRatio = floatFromBits(0x3ecccccdU);
    output->flagRatios[0] = tables.auxiliaryScaleRows[scaleOffset];
    output->flagRatios[1] = tables.auxiliaryScaleRows[scaleOffset + 1];
    output->flagRatios[2] = tables.auxiliaryScaleRows[scaleOffset + 2];

    float peakDecay = services.power(
        divideFloat(native.floatValue635B7C,
                    floatFromBits(tables.auxiliaryRateWords[rateWordOffset + 3])),
        exponent);
    output->peakDecays[2] = peakDecay;
    peakDecay = multiplyFloat(peakDecay, peakDecay);
    output->peakDecays[1] = peakDecay;
    output->peakDecays[0] = multiplyFloat(peakDecay, peakDecay);

    float flagDecay = services.power(
        divideFloat(native.floatValue635B7C,
                    tables.auxiliaryScaleRows[scaleOffset + 3]),
        exponent);
    output->flagDecays[2] = flagDecay;
    flagDecay = multiplyFloat(flagDecay, flagDecay);
    output->flagDecays[1] = flagDecay;
    output->flagDecays[0] = multiplyFloat(flagDecay, flagDecay);

    const float envelopeExponent = multiplyFloat(
        divideFloat(native.floatValue641848, sampleRate), native.floatValue641840);
    output->envelopeDecay = services.power(native.floatValue641830, envelopeExponent);
}

float ComputePamFrequencyResponse(
    float frequency,
    float sampleRate,
    std::int32_t bitRate,
    float curveOffset,
    const PamModelNativeData& native,
    const PamModelInitializationServices& services)
{
    const float maximum = capturedFloat(native, 0x18063aee0ULL);
    if (!(frequency >= 0.0f))
        return maximum;

    float result = addFloat(curveOffset, capturedFloat(native, 0x18063aec4ULL));
    float lowerCoefficient = capturedFloat(native, 0x18063aed4ULL);
    float upperCoefficient = capturedFloat(native, 0x18063af18ULL);
    float slopeCoefficient = capturedFloat(native, 0x18063aed0ULL);
    if (sampleRate < capturedFloat(native, 0x18063af48ULL)) {
        upperCoefficient = capturedFloat(native, 0x18063af0cULL);
        if (bitRate > 77000) {
            float bitrateScale = divideFloat(
                fromInt(subtract32(bitRate, 77000)),
                capturedFloat(native, 0x18063af4cULL));
            float limitedScale = native.floatValue635B7C;
            if (bitrateScale <= native.floatValue635B7C)
                limitedScale = bitrateScale;
            lowerCoefficient = subtractFloat(
                capturedFloat(native, 0x18063aed4ULL),
                multiplyFloat(limitedScale, capturedFloat(native, 0x18063aeccULL)));
            upperCoefficient = addFloat(
                multiplyFloat(limitedScale, capturedFloat(native, 0x18063aee8ULL)),
                capturedFloat(native, 0x18063af0cULL));
            slopeCoefficient = subtractFloat(
                capturedFloat(native, 0x18063aed0ULL),
                multiplyFloat(limitedScale, capturedFloat(native, 0x18063aeb8ULL)));
        }
    }

    // 3F04D1 loads this reference with MOVSD; its low DWORD is not a float.
    const double referenceLog = services.logarithm(
        capturedDouble(native, 0x18063ae48ULL));
    double responseLog = services.logarithm(toDouble(divideFloat(
        upperCoefficient, native.floatValue6372B0)));
    if (greaterEqual(frequency, capturedFloat(native, 0x18063aee4ULL))) {
        if (greater(frequency, native.floatValue6372B0)) {
            const float lowerLog = fromDouble(responseLog);
            const float upperLog = fromDouble(services.logarithm(toDouble(
                divideFloat(frequency, native.floatValue6372B0))));
            float term = divideFloat(
                slopeCoefficient, multiplyFloat(lowerLog, lowerLog));
            term = multiplyFloat(term, upperLog);
            term = multiplyFloat(term, upperLog);
            result = addFloat(term, result);
        }
    } else {
        responseLog = services.logarithm(toDouble(divideFloat(
            frequency, capturedFloat(native, 0x18063aee4ULL))));
        const float referenceLogFloat = fromDouble(referenceLog);
        const float responseLogFloat = fromDouble(responseLog);
        float term = divideFloat(
            lowerCoefficient,
            multiplyFloat(referenceLogFloat, referenceLogFloat));
        term = multiplyFloat(term, responseLogFloat);
        term = multiplyFloat(term, responseLogFloat);
        result = addFloat(term, result);
    }
    if (maximum <= result)
        result = maximum;
    return result;
}

void EncodePamCurve(
    const float* input,
    float* output,
    int count,
    const PamModelStaticTables& tables)
{
    const PamModelNativeData& native = tables.nativeData;
    for (int i = 0; i < count; ++i) {
        const float scaled = multiplyFloat(input[i], native.floatValue63F600);
        const std::int32_t exponent = truncateFloat(
            addFloat(scaled, native.floatValue6370D8));
        const std::int32_t centeredExponent = subtract32(exponent, 0x7f);
        const float fractional = multiplyFloat(
            subtractFloat(scaled, fromInt(centeredExponent)), native.floatValue63F608);
        const std::int32_t tableIndex = truncateFloat(fractional);
        const std::uint32_t resultBits =
            tables.curveEncodeWords[tableIndex] |
            (static_cast<std::uint32_t>(exponent) << 23);
        output[i] = floatFromBits(resultBits);
    }
}

bool lessEqual(float first, float second)
{
    // Preserve COMILE's unordered-as-true branch without an x86 compare.
    return !(first > second);
}

void InitializePamBandFeatures(
    PamModelState* state,
    int frameLength,
    int channelCount,
    float sampleRate,
    int bitRate,
    int field110Value,
    std::uint64_t options,
    const PamModelInitializationServices& services)
{
    const PamModelNativeData& native = services.tables.nativeData;
    const auto* const input = reinterpret_cast<const unsigned char*>(options);
    float curveOffset = 0.0f;
    if (input != nullptr && lessEqual(
            capturedFloat(native, 0x18063ae54ULL),
            divideFloat(fromInt(bitRate), sampleRate))) {
        std::uint32_t inputFlags;
        std::uint32_t inputWord08;
        std::memcpy(&inputFlags, input + 4, sizeof(inputFlags));
        std::memcpy(&inputWord08, input + 8, sizeof(inputWord08));
        const std::uint32_t flag4 = inputFlags & 4u;
        float minimumInput = capturedFloat(native, 0x18063af9cULL);
        if (flag4 != 0) {
            const auto inputValue = [input](std::size_t index) {
                float value;
                std::memcpy(&value, input + 0x2c + index * sizeof(value), sizeof(value));
                return value;
            };
            int processed = 0;
            if (channelCount > 3) {
                const unsigned int vectorCount =
                    (static_cast<unsigned int>(channelCount - 4) >> 2) + 1u;
                processed = static_cast<int>(vectorCount * 4u);
                for (unsigned int group = 0; group < vectorCount; ++group) {
                    for (int lane = 0; lane < 4; ++lane) {
                        const float value = inputValue(group * 4u + static_cast<unsigned int>(lane));
                        if (value != capturedFloat(native, 0x18063aed8ULL) &&
                            value <= minimumInput)
                            minimumInput = value;
                    }
                }
            }
            // The scalar tail is outside the four-lane branch in 3F23B0;
            // it is also the complete path for one or two channels.
            for (int i = processed; i < channelCount; ++i) {
                const float value = inputValue(static_cast<std::size_t>(i));
                if (value != capturedFloat(native, 0x18063aed8ULL) &&
                    value <= minimumInput)
                    minimumInput = value;
            }
        }
        if ((inputFlags & 1u) == 0) {
            if (flag4 != 0)
                curveOffset = subtractFloat(
                    minimumInput, capturedFloat(native, 0x18063af9cULL));
        } else if (inputWord08 > 0x10u) {
            curveOffset = multiplyFloat(
                fromInt(static_cast<std::int32_t>(inputWord08 - 0x10u)),
                capturedFloat(native, 0x18063af90ULL));
            const float minimumOffset = subtractFloat(
                minimumInput, capturedFloat(native, 0x18063af9cULL));
            if (flag4 != 0 && lessEqual(curveOffset, minimumOffset))
                curveOffset = minimumOffset;
        }
    }

    const float half = native.floatValue636920;
    const float frameScale = divideFloat(sampleRate,
        addFloat(fromInt(frameLength), fromInt(frameLength)));
    const float sfbScale = multiplyFloat(sampleRate,
        capturedFloat(native, 0x18063aea4ULL));
    const int bandCount = state->bandCount;
    for (int band = 0; band < bandCount; ++band) {
        // 3F23B0 reads +18: consecutive spectral-line edges, not the
        // interleaved partition-routing bounds at +08.
        const int end = state->bandEdges[band + 1];
        float minimum = native.floatValue636950;
        for (int line = state->bandEdges[band]; line < end; ++line) {
            const float frequency = multiplyFloat(
                subtractFloat(fromInt(line), half), frameScale);
            if (greater(frequency, 0.0f)) {
                const float value = ComputePamFrequencyResponse(
                    frequency, sampleRate, bitRate, curveOffset, native, services);
                if (lessEqual(value, minimum))
                    minimum = value;
            }
        }
        state->bandCurve[band] = minimum;
    }

    for (int band = 0; band < state->sfbCount; ++band) {
        // The matching short pass reads +20 edges in full-frame units.
        const int end = state->sfbEdges[band + 1];
        float minimum = native.floatValue636950;
        for (int line = state->sfbEdges[band]; line < end; line += 8) {
            const int roundedLine = add32(line, (line >> 31) & 7);
            const int coefficientGroup = roundedLine >> 3;
            const float frequency = multiplyFloat(
                addFloat(fromInt(coefficientGroup), half),
                divideFloat(sfbScale, addFloat(fromInt(frameLength), fromInt(frameLength))));
            const float value = ComputePamFrequencyResponse(
                frequency, sampleRate, bitRate, curveOffset, native, services);
            if (lessEqual(value, minimum))
                minimum = value;
        }
        state->sfbCurve[band] = minimum;
    }

    EncodePamCurve(state->bandCurve, state->bandCurve2, bandCount, services.tables);
    EncodePamCurve(state->sfbCurve, state->sfbCurve2, state->sfbCount, services.tables);

    for (int i = 0; i < state->lineCount; ++i)
        state->lineCurve[i] = ComputePamFrequencyResponse(
            state->centers[i], sampleRate, bitRate, curveOffset, native, services);

    if (bitRate > 80000 && field110Value > 32 && frameLength == 0x400) {
        float value = divideFloat(
            fromInt(subtract32(bitRate, 80000)),
            capturedFloat(native, 0x18063af40ULL));
        if (value <= native.floatValue635B7C)
            state->historyBlend = value;
        else
            state->historyBlend =
                native.floatValue635B7C;
        return;
    }
    state->historyBlend = 0.0f;
}

int MapPamBandIndex(
    float scale, float sampleRate, int halfFrameLength,
    int bandCount, const int* bandEdges)
{
    const float normalized = divideFloat(scale, sampleRate);
    const float doubled = addFloat(normalized, normalized);
    const float scaled = multiplyFloat(doubled, fromInt(halfFrameLength));
    const int target = truncateFloat(addFloat(scaled, 0.5f));
    if (halfFrameLength <= target)
        return bandCount - 1;

    unsigned int selected = 0;
    unsigned int scan = 0;
    if (bandCount > 0) {
        do {
            selected = scan;
            if (target < bandEdges[scan + 1])
                break;
            ++selected;
            ++scan;
        } while (scan < static_cast<unsigned int>(bandCount));
    }
    unsigned int result = selected + 1;
    if (subtract32(target, bandEdges[selected]) <=
        subtract32(bandEdges[static_cast<std::size_t>(selected) + 1], target))
        result = selected;
    return static_cast<int>(result);
}

void InitializePamScaleCurve(
    PamModelState* state,
    int bitRate,
    float sampleRate,
    std::uint8_t byteOption,
    const PamModelInitializationServices& services)
{
    const PamScaleClassTableBindings& rateTables = NativePamScaleClassTables();
    int rateClass = 0;
    if (bitRate > 6000) {
        do {
            ++rateClass;
            const int threshold = rateClass < 30
                ? rateTables.bitRateThresholds[rateClass]
                : services.tables.nativeData.frequencyClassBoundaries[1];
            if (!(threshold < bitRate))
                break;
        } while (rateClass < 30);
    }
    if (rateClass > 0) {
        const int lower = rateTables.bitRateThresholds[rateClass - 1];
        const int upper = rateClass < 30
            ? rateTables.bitRateThresholds[rateClass]
            : services.tables.nativeData.frequencyClassBoundaries[1];
        const float midpoint = multiplyFloat(
            fromInt(add32(lower, upper)), rateTables.midpointMultiplier);
        if (fromInt(bitRate) < midpoint)
            --rateClass;
    }

    int lowerClass = state->lowerClass;
    if (lowerClass < 1) {
        const int upperClass = state->upperClass;
        lowerClass = upperClass < 0 ? upperClass : 0;
    }
    const int requestedClass = add32(lowerClass, rateClass);
    const int frequencyClass = ClassifyPamFrequency(sampleRate, services.tables);
    const int rowClass = requestedClass > 29 ? 29 : requestedClass;
    const int columnClass = frequencyClass > 11 ? 11 : frequencyClass;
    const int mappedClass = MapPamClass(services.tables, rowClass, columnClass);

    float* const output = state->bandCurve3;
    const int count = state->bandCount;
    if (byteOption == 0 || mappedClass > 13) {
        for (int i = 0; i < count; ++i)
            output[i] = floatFromBits(0x447a0000u);
        state->scaleCurveEnabled = 0;
        return;
    }

    if (state->tableCount > 0) {
        const PamModelClassCurveRow& curve =
            services.tables.classCurveRows[static_cast<std::size_t>(mappedClass)];
        float previousValue = curve.values[0];
        float previousEnd = 0.0f;
        int outputIndex = 0;
        const float outputCount = fromInt(count);
        const float transformScale = capturedFloat(
            services.tables.nativeData, 0x18063af60ULL);
        const float powerBase = floatFromBits(0x41200000u);
        for (int segment = 0; segment < state->tableCount; ++segment) {
            const float nextValue = curve.values[segment + 1];
            const float endPosition = multiplyFloat(outputCount, curve.values[segment]);
            const int endIndex = truncateFloat(addFloat(
                endPosition, services.tables.nativeData.floatValue636920));
            while (outputIndex < endIndex) {
                float exponent = multiplyFloat(
                    subtractFloat(fromInt(outputIndex), previousEnd),
                    subtractFloat(nextValue, previousValue));
                exponent = divideFloat(exponent, subtractFloat(endPosition, previousEnd));
                exponent = addFloat(exponent, previousEnd);
                exponent = multiplyFloat(exponent, transformScale);
                output[outputIndex] = services.power(powerBase, exponent);
                ++outputIndex;
            }
            previousValue = nextValue;
            previousEnd = endPosition;
        }
        if (outputIndex <= count - 1) {
            int index = outputIndex;
            do {
                output[index] = index == 0
                    ? services.tables.nativeData.floatValue636948
                    : output[index - 1];
                ++index;
            } while (index < count);
        }
    }
    state->scaleCurveEnabled = 1;
}

// PLACEHOLDER

}  // namespace

PsychoacousticParametersOwner::~PsychoacousticParametersOwner()
{
    Release();
}

void PsychoacousticParametersOwner::Release() noexcept
{
    if (releaseAllocation_ != nullptr) {
        for (std::size_t i = allocationCount_; i != 0; --i)
            if (allocations_[i - 1] != nullptr)
                releaseAllocation_(allocations_[i - 1]);
    }
    std::memset(allocations_, 0, sizeof(allocations_));
    allocationCount_ = 0;
    releaseAllocation_ = nullptr;
    modelState_ = nullptr;
}

bool PsychoacousticParametersOwner::Empty() const noexcept
{
    return allocationCount_ == 0;
}

void* InitializeOwnedPsychoacousticParameters(
    PsychoacousticParametersOwner& owner,
    void* modelState,
    const PamModelInitializationParameters& parameters,
    const PamModelInitializationServices& services)
{
    PamModelState* const state = ::new (modelState) PamModelState;
    const PamModelStaticTables& tables = services.tables;
    const PamModelNativeData& native = tables.nativeData;
    owner.releaseAllocation_ = services.releaseAllocation;
    owner.modelState_ = modelState;

    const float minimumSampleRate = capturedFloat(native, 0x18063aef0ULL);
    const float maximumSampleRate = capturedFloat(native, 0x18063af5cULL);
    const float splitThreshold0 = capturedFloat(native, 0x18063aef4ULL);
    const float splitThreshold1 = capturedFloat(native, 0x18063af00ULL);
    const float splitThreshold2 = capturedFloat(native, 0x18063af1cULL);
    const float splitThreshold3 = capturedFloat(native, 0x18063af2cULL);
    const float splitThreshold4 = capturedFloat(native, 0x18063af44ULL);
    const float splitThreshold5 = capturedFloat(native, 0x18063af58ULL);
    const float unitScale = native.floatValue635B7C;
    const float energyScale = native.floatValue636920;
    const float powerBias = capturedFloat(native, 0x18063ae2cULL);
    const float levelDenScale = capturedFloat(native, 0x18063aec8ULL);
    const float levelLogScale = capturedFloat(native, 0x18063aebcULL);
    const float powExpScale = capturedFloat(native, 0x18063ae30ULL);
    const float logScale = floatFromBits(0x41200000u);
    const float slopeScale = capturedFloat(native, 0x18063aec0ULL);
    const float spreadLimit = capturedFloat(native, 0x18063ae74ULL);
    const float slopeMul0 = capturedFloat(native, 0x18063af90ULL);
    const float slopeMul1 = capturedFloat(native, 0x18063aeb4ULL);
    const float slopeMul2 = capturedFloat(native, 0x18063af98ULL);
    const float slopeMul3 = capturedFloat(native, 0x18063aeb8ULL);
    const float upperExpMul = capturedFloat(native, 0x18063af80ULL);
    const float lowerExpMul = capturedFloat(native, 0x18063af78ULL);
    const float highSplitRate = capturedFloat(native, 0x18063af18ULL);
    const float midSplitRate = capturedFloat(native, 0x18063aefcULL);
    const float bandScale0 = capturedFloat(native, 0x18063aedcULL);
    const float bandScale1 = capturedFloat(native, 0x18063aeecULL);
    const double levelDivNum = capturedDouble(native, 0x18063ae90ULL);
    const double levelDivBias = native.doubleValue633408;
    const float lineStep = divideFloat(
        parameters.sampleRate,
        fromInt(add32(parameters.frameLength, parameters.frameLength)));

    void* allocationStatus = nullptr;
    const auto track = [&](void* allocation) {
        owner.allocations_[owner.allocationCount_++] = allocation;
        return allocation;
    };
    const auto allocateBytes = [&](long long bytes, int errorLine, void** output) -> void* {
        allocationStatus = nullptr;
        *output = track(services.allocateBytes(bytes, &allocationStatus));
        return allocationStatus == nullptr
            ? nullptr
            : makeAllocationError(services, errorLine, allocationStatus);
    };
    const auto allocateArray = [&](long long count, unsigned long long elementSize,
                                   int errorLine, void** output) -> void* {
        allocationStatus = nullptr;
        *output = track(services.allocateArray(count, elementSize, &allocationStatus));
        return allocationStatus == nullptr
            ? nullptr
            : makeAllocationError(services, errorLine, allocationStatus);
    };

    const PamModelBandTableView* const bandTable =
        services.lookupBandTable(parameters.frameLength, parameters.sampleRate, 0);
    const int bandEdgeCount = bandTable->edgeCount;
    if (bandEdgeCount > static_cast<int>(kPamLongBandCountLimit))
        return makeUnsupportedInputError(services, 0xb72);
    void* pointer = nullptr;
    if (void* error = allocateBytes(
            static_cast<long long>(bandEdgeCount + 1) * 4, 0xb25, &pointer))
        return error;
    state->bandEdges = ::new (pointer) int[static_cast<std::size_t>(bandEdgeCount + 1)];
    for (int i = 0; i <= bandEdgeCount; ++i)
        state->bandEdges[i] = bandTable->edges[i];
    state->bandCount = bandEdgeCount;

    const PamModelBandTableView* const sfbTable =
        services.lookupBandTable(parameters.frameLength, parameters.sampleRate, 2);
    int sfbEdgeCount = 0;
    if (sfbTable != nullptr) {
        sfbEdgeCount = sfbTable->edgeCount;
        if (sfbEdgeCount > static_cast<int>(kPamShortBandCountLimit))
            return makeUnsupportedInputError(services, 0xb72);
        if (void* error = allocateBytes(
                static_cast<long long>(sfbEdgeCount + 1) * 4, 0xb35, &pointer))
            return error;
        state->sfbEdges = ::new (pointer) int[static_cast<std::size_t>(sfbEdgeCount + 1)];
        for (int i = 0; i <= sfbEdgeCount; ++i)
            state->sfbEdges[i] = static_cast<int>(sfbTable->edges[i]) << 3;
    }
    state->sfbCount = sfbEdgeCount;

    if (greater(minimumSampleRate, parameters.sampleRate) ||
        greaterEqual(parameters.sampleRate, maximumSampleRate))
        return makeUnsupportedInputError(services, 0xb72);

    int splitStart = 0;
    int splitCount = 0;
    int splitEnd = 0;
    if (greater(splitThreshold0, parameters.sampleRate)) {
        splitStart = 6;
        splitCount = 2;
        splitEnd = 0x26;
    } else if (greater(splitThreshold1, parameters.sampleRate)) {
        splitStart = 5;
        splitCount = 2;
        splitEnd = 0x29;
    } else if (greater(splitThreshold2, parameters.sampleRate)) {
        splitStart = 0x2e;
        splitCount = 4;
        splitEnd = 0x2e;
    } else if (greater(splitThreshold3, parameters.sampleRate)) {
        splitStart = 0x1f;
        splitCount = 1;
        splitEnd = 0x2b;
    } else if (greater(splitThreshold4, parameters.sampleRate)) {
        splitStart = 0x1f;
        splitCount = 4;
        splitEnd = 0x27;
    } else if (greater(splitThreshold5, parameters.sampleRate) ||
               greater(maximumSampleRate, parameters.sampleRate)) {
        splitStart = 0x20;
        splitCount = 1;
        splitEnd = 0x29;
    }

    const int lineCapacity = add32(
        add32(add32(multiply32(splitStart, 2), splitEnd), splitCount), state->bandCount);
    if (void* error = allocateArray(lineCapacity, 4, 0xba6, &pointer))
        return error;
    int* const lines = ::new (pointer) int[static_cast<std::size_t>(lineCapacity)];
    state->lines = lines;

    int linePosition = 0;
    int band = 0;
    long long bandIndex = 0;
    long long writeIndex = 0;
    for (; band < subtract32(state->bandCount, 1); ++band, ++bandIndex) {
        lines[writeIndex] = state->bandEdges[bandIndex];
        int step;
        if (bandIndex < splitStart) {
            const int width = subtract32(
                state->bandEdges[bandIndex + 1], state->bandEdges[bandIndex]);
            lines[writeIndex + 1] = add32(state->bandEdges[bandIndex], width / 4);
            lines[writeIndex + 2] = add32(
                state->bandEdges[bandIndex], multiply32(width, 2) / 4);
            lines[writeIndex + 3] = add32(
                state->bandEdges[bandIndex], multiply32(width, 3) / 4);
            step = 4;
        } else if (bandIndex < splitEnd) {
            const int width = subtract32(
                state->bandEdges[bandIndex + 1], state->bandEdges[bandIndex]);
            lines[writeIndex + 1] = add32(state->bandEdges[bandIndex], width / 2);
            step = 2;
        } else {
            step = 1;
        }
        linePosition = add32(linePosition, step);
        writeIndex += step;
    }
    if (splitCount != 0) {
        const long long tailIndex = linePosition;
        linePosition = add32(linePosition, splitCount);
        for (int i = 0; i < splitCount; ++i) {
            const int width = subtract32(
                state->bandEdges[static_cast<long long>(band) + 1], state->bandEdges[band]);
            lines[tailIndex + i] = add32(
                state->bandEdges[band], multiply32(width, i) / splitCount);
        }
    }
    lines[static_cast<long long>(linePosition)] = state->bandEdges[state->bandCount];
    state->lineCount = linePosition;

    const long long lineBytes = static_cast<long long>(state->lineCount) * 4;
    const long long slopeBytes = static_cast<long long>(subtract32(state->lineCount, 1)) * 4;
    const long long bandBytes = static_cast<long long>(state->bandCount) * 4;
    const long long sfbBytes = static_cast<long long>(state->sfbCount) * 4;
    const long long lineBoundsBytes = static_cast<long long>(state->lineCount) * 8;
    const long long sfbBoundsBytes = static_cast<long long>(state->sfbCount) * 8;
#define PAM_ALLOCATE_FIELD(field, bytes, line) \
    do { \
        if (void* error = allocateBytes((bytes), (line), &pointer)) return error; \
        using Element = std::remove_pointer_t<decltype(state->field)>; \
        state->field = ::new (pointer) Element[static_cast<std::size_t>(bytes) / sizeof(Element)]; \
    } while (false)
    PAM_ALLOCATE_FIELD(centers, lineBytes, 0xbd5);
    PAM_ALLOCATE_FIELD(lineWidth, lineBytes, 0xbd7);
    PAM_ALLOCATE_FIELD(spreadWeight, lineBytes, 0xbd9);
    PAM_ALLOCATE_FIELD(lineRatio, lineBytes, 0xbdb);
    PAM_ALLOCATE_FIELD(lineLog, lineBytes, 0xbdd);
    PAM_ALLOCATE_FIELD(lineLogA, lineBytes, 0xbdf);
    PAM_ALLOCATE_FIELD(lineExpA, lineBytes, 0xbe1);
    PAM_ALLOCATE_FIELD(slope, lineBytes, 0xbe3);
    PAM_ALLOCATE_FIELD(lowerCount, lineBytes, 0xbe5);
    PAM_ALLOCATE_FIELD(upperCount, lineBytes, 0xbe7);
    PAM_ALLOCATE_FIELD(spreadInv, lineBytes, 0xbe9);
    PAM_ALLOCATE_FIELD(bandBounds, lineBoundsBytes, 0xbeb);
    PAM_ALLOCATE_FIELD(sfbBounds, sfbBoundsBytes, 0xbed);
    PAM_ALLOCATE_FIELD(slopeScale0, slopeBytes, 0xbef);
    PAM_ALLOCATE_FIELD(slopeScale1, slopeBytes, 0xbf1);
    PAM_ALLOCATE_FIELD(slopeScale2, slopeBytes, 0xbf3);
    PAM_ALLOCATE_FIELD(slopeScale3, lineBytes, 0xbf5);
    PAM_ALLOCATE_FIELD(upperExp, lineBytes, 0xbf7);
    PAM_ALLOCATE_FIELD(lowerExp, lineBytes, 0xbf9);
    PAM_ALLOCATE_FIELD(windowLength, lineBytes, 0xbfb);
    PAM_ALLOCATE_FIELD(lineCurve, lineBytes, 0xbfe);
    PAM_ALLOCATE_FIELD(lineCurve2, lineBytes, 0xc00);
    PAM_ALLOCATE_FIELD(bandCurve, bandBytes, 0xc02);
    PAM_ALLOCATE_FIELD(sfbCurve, sfbBytes, 0xc04);
    PAM_ALLOCATE_FIELD(bandCurve2, bandBytes, 0xc06);
    PAM_ALLOCATE_FIELD(sfbCurve2, sfbBytes, 0xc08);
    PAM_ALLOCATE_FIELD(sfbWidthLog, sfbBytes, 0xc0a);
    PAM_ALLOCATE_FIELD(sfbEdgeLog, sfbBytes, 0xc0c);
    PAM_ALLOCATE_FIELD(bandEdgeLog, bandBytes, 0xc0e);
    PAM_ALLOCATE_FIELD(sfbCurve3, sfbBytes, 0xc10);
    PAM_ALLOCATE_FIELD(bandCurve3, bandBytes, 0xc13);
    if (void* error = allocateBytes(0xc, 0xc16, &pointer))
        return error;
    state->tablePtr = pointer;
#undef PAM_ALLOCATE_FIELD
    state->tableCount = 3;

    float* const initialCenters = state->centers;
    for (long long i = 0; i < state->lineCount; ++i) {
        const int centerIndex = add32(lines[i + 1], lines[i]);
        state->centers[i] = multiplyFloat(
            multiplyFloat(fromInt(centerIndex), energyScale), lineStep);
        const int widthIndex = subtract32(lines[i + 1], lines[i]);
        state->lineWidth[i] = multiplyFloat(fromInt(widthIndex), lineStep);
        const float denominator = multiplyFloat(
            addFloat(multiplyFloat(initialCenters[i], powerBias), unitScale), levelDenScale);
        const float weight = divideFloat(unitScale, denominator);
        state->lineRatio[i] = multiplyFloat(weight, lineStep);
        state->spreadWeight[i] = multiplyFloat(weight, state->lineWidth[i]);

        state->lineLog[i] = multiplyFloat(
            fromDouble(services.logarithm(toDouble(state->lineRatio[i]))), logScale);
        const double centerRatio = divideDouble(levelDivNum, toDouble(state->centers[i]));
        const double curveInput = divideDouble(
            levelDivBias, addDouble(centerRatio, levelDivBias));
        state->lineLogA[i] = multiplyFloat(
            fromDouble(services.logarithm(curveInput)), levelLogScale);
        const float exponent = multiplyFloat(state->lineLogA[i], powExpScale);
        state->lineExpA[i] = services.power(logScale, exponent);
    }

    state->modeFlag = 0;
    for (long long i = 0; i < subtract32(state->lineCount, 1); ++i) {
        const float highInput = addFloat(
            multiplyFloat(initialCenters[i + 1], powerBias), unitScale);
        const float high = multiplyFloat(
            fromDouble(services.logarithm(toDouble(highInput))), slopeScale);
        const float lowInput = addFloat(
            multiplyFloat(initialCenters[i], powerBias), unitScale);
        const double lowResult = services.logarithm(toDouble(lowInput));
        state->slope[i] = subtractFloat(
            high, multiplyFloat(fromDouble(lowResult), slopeScale));
    }

    float* const slopes = state->slope;
    int currentLineCount = state->lineCount;
    long long lowerIndex = 0;
    long long upperIndex = 0;
    float lowerSum = 0.0f;
    float upperSum = 0.0f;
    for (long long i = 0; i < currentLineCount; ++i) {
        unsigned int lowerCount = 0;
        unsigned int upperCount = 0;
        if (i > 0) {
            lowerSum = addFloat(lowerSum, slopes[i - 1]);
            upperSum = subtractFloat(upperSum, slopes[i - 1]);
        }
        if (greater(lowerSum, spreadLimit)) {
            do {
                lowerSum = subtractFloat(lowerSum, slopes[lowerIndex]);
                ++lowerIndex;
                ++lowerCount;
            } while (greater(lowerSum, spreadLimit));
            currentLineCount = state->lineCount;
        }
        if (greater(spreadLimit, upperSum)) {
            const int lastLine = subtract32(currentLineCount, 1);
            do {
                if (upperIndex >= lastLine)
                    break;
                upperSum = addFloat(upperSum, slopes[upperIndex]);
                ++upperIndex;
                ++upperCount;
            } while (greater(spreadLimit, upperSum));
        }
        const float sum = addFloat(upperSum, lowerSum);
        state->lowerCount[i] = signed32(lowerCount);
        state->spreadInv[i] = divideFloat(unitScale, sum);
        state->upperCount[i] = signed32(upperCount);
        currentLineCount = state->lineCount;
    }

    long long scanLine = 1;
    for (long long i = 0; i < state->bandCount; ++i) {
        const int firstEdge = state->bandEdges[i];
        while (lines[scanLine] <= firstEdge)
            ++scanLine;
        state->bandBounds[2 * i] = signed32(static_cast<unsigned int>(scanLine - 1));
        const int lastEdge = subtract32(state->bandEdges[i + 1], 1);
        while (lines[scanLine] <= lastEdge)
            ++scanLine;
        state->bandBounds[2 * i + 1] = signed32(static_cast<unsigned int>(scanLine - 1));
    }

    scanLine = 1;
    for (long long i = 0; i < state->sfbCount; ++i) {
        const int firstEdge = state->sfbEdges[i];
        while (lines[scanLine] <= firstEdge)
            ++scanLine;
        state->sfbBounds[2 * i] = signed32(static_cast<unsigned int>(scanLine - 1));
        const int lastEdge = subtract32(state->sfbEdges[i + 1], 1);
        while (lines[scanLine] <= lastEdge)
            ++scanLine;
        state->sfbBounds[2 * i + 1] = signed32(static_cast<unsigned int>(scanLine - 1));
    }

    for (long long i = 0; i < state->sfbCount; ++i) {
        const int width = subtract32(state->sfbEdges[i + 1], state->sfbEdges[i]);
        state->sfbEdgeLog[i] = multiplyFloat(
            fromDouble(services.logarithm(toDouble(fromInt(width)))), logScale);
    }
    for (long long i = 0; i < state->bandCount; ++i) {
        const int width = subtract32(state->bandEdges[i + 1], state->bandEdges[i]);
        state->bandEdgeLog[i] = multiplyFloat(
            fromDouble(services.logarithm(toDouble(fromInt(width)))), logScale);
    }

    const PamModelBandTableView* const widthTable =
        services.lookupBandTable(parameters.frameLength, parameters.sampleRate, 2);
    if (state->sfbCount > 0) {
        const std::uint16_t* edges = widthTable->edges;
        long long i = 0;
        do {
            const int width = static_cast<int>(edges[1]) - static_cast<int>(edges[0]);
            state->sfbWidthLog[i] = multiplyFloat(
                fromDouble(services.logarithm(toDouble(fromInt(width)))), logScale);
            ++i;
            ++edges;
        } while (i < state->sfbCount);
    }

    for (long long i = 0; i < subtract32(state->lineCount, 1); ++i) {
        state->slopeScale0[i] = multiplyFloat(state->slope[i], slopeMul0);
        state->slopeScale1[i] = multiplyFloat(state->slope[i], slopeMul1);
        state->slopeScale2[i] = multiplyFloat(state->slope[i], slopeMul2);
        state->slopeScale3[i] = multiplyFloat(state->slope[i], slopeMul3);
        state->upperExp[i + 1] = services.power(
            logScale, multiplyFloat(state->slope[i], upperExpMul));
        state->lowerExp[i] = services.power(
            logScale, multiplyFloat(state->slope[i], lowerExpMul));
    }
    // The reverse envelope pass reads one weight at the terminal sample.
    if (state->lineCount > 0)
        state->slopeScale3[state->lineCount - 1] = 0.0f;
    state->upperExp[0] = 0.0f;
    state->lowerExp[static_cast<long long>(state->lineCount) - 1] = 0.0f;

    for (long long i = 0; i < state->lineCount; ++i) {
        long long index = i;
        float sum = 0.0f;
        while (index >= 0) {
            sum = addFloat(sum, state->spreadWeight[index]);
            --index;
            if (!greater(energyScale, sum))
                break;
        }
        state->windowLength[i] = static_cast<int>(index + 1);
    }

    InitializePamBandFeatures(
        state, parameters.frameLength, parameters.channelCount, parameters.sampleRate,
        parameters.bitRate, parameters.field110Value, parameters.options, services);
    const int halfWrappedLength =
        add32(parameters.frameLength, parameters.frameLength) / 2;
    state->bandIndex0 = MapPamBandIndex(
        bandScale0, parameters.sampleRate, halfWrappedLength,
        state->bandCount, state->bandEdges);
    state->bandIndex1 = MapPamBandIndex(
        bandScale1, parameters.sampleRate, halfWrappedLength,
        state->bandCount, state->bandEdges);

    state->halfScale = energyScale;
    const std::uint64_t tuningScaleBits = 0x3f8ccccdULL;
    std::memcpy(reinterpret_cast<unsigned char*>(state) + 0x1a4,
                &tuningScaleBits, sizeof(tuningScaleBits));
    state->classScale = 0.0f;
    state->energyScale = ComputePamOutputScale(
        parameters.bitRate, 0, parameters.sampleRate, parameters.convertedRate,
        parameters.channelCount, parameters.stateScale, parameters.field118Value,
        parameters.field110Value, parameters.profileFlag, parameters.byteOption,
        services);
    state->output = parameters.auxiliaryInputConfiguration;
    state->output->flags = 0;

    if (parameters.wordOption == 3 ||
        (parameters.wordOption == 2 && parameters.bitRate >= 96000))
        state->output->flags |= 1u;
    if (parameters.field110Value > 32 && parameters.profileFlag == 0) {
        bool enable = greater(parameters.sampleRate, highSplitRate) && parameters.bitRate > 32000;
        if (!enable)
            enable = greaterEqual(highSplitRate, parameters.sampleRate) &&
                     greater(parameters.sampleRate, midSplitRate) &&
                     parameters.bitRate > 24000;
        if (enable)
            state->output->flags |= 2u;
    }

    InitializePamScaleCurve(
        state, parameters.bitRate, parameters.sampleRate,
        parameters.byteOption, services);
    InitializePamClassBounds(
        state, parameters.bitRate, parameters.sampleRate, services);
    const std::uint32_t tuningInput = 0;
    InitializePamTuningParameters(
        parameters.sampleRate, parameters.bitRate, parameters.field118Value,
        static_cast<unsigned int>(parameters.profileFlag), parameters.byteOption,
        parameters.channelCount, &tuningInput, state, services);
    return nullptr;
}

namespace {

void ReinitializePamTuning(
    void* const modelState,
    const PamModelInitializationParameters& parameters,
    const PamModelInitializationServices& services,
    const std::int32_t tuning)
{
    std::uint32_t tuningWord;
    std::memcpy(&tuningWord, &tuning, sizeof(tuningWord));
    InitializePamTuningParameters(
        parameters.sampleRate, parameters.bitRate, parameters.field118Value,
        static_cast<unsigned int>(parameters.profileFlag), parameters.byteOption,
        parameters.channelCount, &tuningWord,
        static_cast<PamModelState*>(modelState), services);
}

std::int32_t readPamInt(const void* const base, const std::size_t offset)
{
    std::int32_t value;
    std::memcpy(&value, static_cast<const unsigned char*>(base) + offset,
                sizeof(value));
    return value;
}

float readPamFloat(const void* const base, const std::size_t offset)
{
    float value;
    std::memcpy(&value, static_cast<const unsigned char*>(base) + offset,
                sizeof(value));
    return value;
}

void writePamInt(void* const base, const std::size_t offset,
                 const std::int32_t value)
{
    std::memcpy(static_cast<unsigned char*>(base) + offset, &value,
                sizeof(value));
}

void writePamFloat(void* const base, const std::size_t offset, const float value)
{
    std::memcpy(static_cast<unsigned char*>(base) + offset, &value,
                sizeof(value));
}

bool signedAddOverflows(const std::int32_t first, const std::int32_t second,
                        const std::int32_t result) noexcept
{
    const std::uint32_t firstBits = static_cast<std::uint32_t>(first);
    const std::uint32_t secondBits = static_cast<std::uint32_t>(second);
    const std::uint32_t resultBits = static_cast<std::uint32_t>(result);
    return ((firstBits ^ resultBits) & (secondBits ^ resultBits) & 0x80000000u) != 0;
}

}  // namespace

void UpdatePamCbrTuningSelectorZero(
    void* const modelState, void* const bitstreamState,
    const bool hasActiveBands,
    const PamModelInitializationParameters& parameters,
    const PamModelInitializationServices& services)
{
    if (!hasActiveBands)
        return;

    auto* const state = static_cast<PamModelState*>(modelState);
    const std::int32_t totalBits = readPamInt(bitstreamState, 0x410);
    const std::int32_t fourTimesBits = signed32(
        static_cast<std::uint32_t>(totalBits) * 4u);
    const float targetBits = readPamFloat(bitstreamState, 0x42c);
    const float scaledBits = fromInt(fourTimesBits);
    if (!greater(scaledBits, targetBits))
        return;

    const float measuredRatio = divideFloat(fromInt(totalBits), targetBits);
    const float cappedRatio = detail::MinFloat32SecondOnTie(
        floatFromBits(0x3fc00000u), measuredRatio);
    const float updatedWeight = addFloat(
        multiplyFloat(cappedRatio, floatFromBits(0x3cf5c280u)),
        multiplyFloat(state->field1a4, floatFromBits(0x3f7851ecu)));
    state->field1a4 = updatedWeight;

    std::int32_t tuning = readPamInt(modelState, 0x1a8);
    if (greater(updatedWeight, floatFromBits(0x3f8ccccdu))) {
        state->field1a4 = floatFromBits(0x3f8ccccdu);
        if (tuning <= -4)
            return;
        tuning = signed32(static_cast<std::uint32_t>(tuning) - 1u);
    } else if (greater(floatFromBits(0x3f666666u), updatedWeight)) {
        state->field1a4 = floatFromBits(0x3f666666u);
        if (tuning >= 4)
            return;
        tuning = signed32(static_cast<std::uint32_t>(tuning) + 1u);
    } else {
        return;
    }

    writePamInt(modelState, 0x1a8, tuning);
    state->field1a4 = floatFromBits(0x3f800000u);
    ReinitializePamTuning(modelState, parameters, services, tuning);
}

void UpdatePamAbrTuningSelectorZero(
    void* const modelState, void* const bitstreamState,
    const bool hasActiveBands,
    const PamModelInitializationParameters& parameters,
    const PamModelInitializationServices& services)
{
    if (!hasActiveBands)
        return;

    const float targetBitsFloat = readPamFloat(bitstreamState, 0x454);
    const std::int32_t targetBits = truncateFloat(targetBitsFloat);
    const float targetBitsValue = fromInt(targetBits);
    const float lower = readPamFloat(bitstreamState, 0x450);
    const float upper = readPamFloat(bitstreamState, 0x458);
    const float smoothed = readPamFloat(bitstreamState, 0x428);
    const std::int32_t sampleCount = readPamInt(bitstreamState, 0x438);
    const std::int32_t cooldown = readPamInt(bitstreamState, 0x440);
    std::int32_t tuning = readPamInt(modelState, 0x1a8);
    bool decreaseTuning = false;

    const float upperMidpoint = multiplyFloat(
        addFloat(targetBitsValue, upper), floatFromBits(0x3f000000u));
    if (greater(smoothed, upperMidpoint)) {
        if (sampleCount >= 0x285 && tuning >= -3) {
            decreaseTuning = true;
        } else if (sampleCount < 0x1ae) {
            const std::int32_t probe = signed32(
                static_cast<std::uint32_t>(tuning) + 2u);
            const bool overflow = signedAddOverflows(tuning, 2, probe);
            decreaseTuning = tuning != -2 && overflow == (probe < 0);
        } else if (sampleCount <= 0x284) {
            const std::int32_t probe = signed32(
                static_cast<std::uint32_t>(tuning) + 3u);
            const bool overflow = signedAddOverflows(tuning, 3, probe);
            decreaseTuning = tuning != -3 && overflow == (probe < 0);
        }
    }

    float adjustedSmoothed;
    std::int32_t nextTuning;
    if (decreaseTuning) {
        nextTuning = signed32(static_cast<std::uint32_t>(tuning) - 1u);
        if (sampleCount > 0xd7) {
            const float capped = detail::MinFloat32SecondOnTie(smoothed, upper);
            adjustedSmoothed = multiplyFloat(
                addFloat(capped, targetBitsValue), floatFromBits(0x3f000000u));
        } else {
            const std::int32_t tripleTarget = signed32(
                static_cast<std::uint32_t>(targetBits) * 3u);
            adjustedSmoothed = multiplyFloat(
                addFloat(fromInt(tripleTarget), upper),
                floatFromBits(0x3e800000u));
        }
    } else {
        if (greater(smoothed, targetBitsValue) && tuning > 0 && cooldown < 1) {
            nextTuning = signed32(static_cast<std::uint32_t>(tuning) - 1u);
            if (sampleCount > 0xd7) {
                const float capped = detail::MinFloat32SecondOnTie(smoothed, upper);
                adjustedSmoothed = multiplyFloat(
                    addFloat(capped, targetBitsValue), floatFromBits(0x3f000000u));
            } else {
                const std::int32_t tripleTarget = signed32(
                    static_cast<std::uint32_t>(targetBits) * 3u);
                adjustedSmoothed = multiplyFloat(
                    addFloat(fromInt(tripleTarget), upper),
                    floatFromBits(0x3e800000u));
            }
        } else {
            const float lowerMidpoint = multiplyFloat(
                addFloat(targetBitsValue, lower), floatFromBits(0x3f000000u));
            if (!greater(lowerMidpoint, smoothed) || tuning > 3) {
                if (!greater(targetBitsValue, smoothed) || tuning >= 0 || cooldown > 0)
                    return;
            }

            nextTuning = signed32(static_cast<std::uint32_t>(tuning) + 1u);
            if (sampleCount > 0xd7) {
                const float capped = detail::MaxFloat32SecondOnTie(smoothed, lower);
                adjustedSmoothed = multiplyFloat(
                    addFloat(capped, targetBitsValue), floatFromBits(0x3f000000u));
            } else {
                const std::int32_t tripleTarget = signed32(
                    static_cast<std::uint32_t>(targetBits) * 3u);
                adjustedSmoothed = multiplyFloat(
                    addFloat(fromInt(tripleTarget), lower),
                    floatFromBits(0x3e800000u));
            }
        }
    }

    writePamInt(modelState, 0x1a8, nextTuning);
    writePamInt(bitstreamState, 0x440, 0x28);
    writePamFloat(bitstreamState, 0x428, adjustedSmoothed);
    ReinitializePamTuning(modelState, parameters, services, nextTuning);
}

void UpdatePamCvbrTuningSelectorZero(
    void* modelState, void* bitstreamState, const bool hasActiveBands,
    const PamModelInitializationParameters& parameters,
    const PamModelInitializationServices& services)
{
    if (!hasActiveBands)
        return;
    auto* const state = static_cast<PamModelState*>(modelState);
    auto* const bits = static_cast<unsigned char*>(bitstreamState);
    auto readFloat = [&](const std::size_t offset) {
        float value;
        std::memcpy(&value, bits + offset, sizeof(value));
        return value;
    };
    auto readInt = [&](const std::size_t offset) {
        std::int32_t value;
        std::memcpy(&value, bits + offset, sizeof(value));
        return value;
    };
    auto writeInt = [&](const std::size_t offset, const std::int32_t value) {
        std::memcpy(bits + offset, &value, sizeof(value));
    };
    // Native C 3EA7E0; constants are from existing 6374B0 and 63741C captures.
    const float upper = readFloat(0x458);
    const float lower = readFloat(0x450);
    const float average = readFloat(0x420);
    const float recent = readFloat(0x424);
    float smoothed = readFloat(0x428);
    std::int32_t tuning;
    std::memcpy(&tuning, reinterpret_cast<unsigned char*>(state) + 0x1A8,
                sizeof(tuning));
    const float upperTrigger = multiplyFloat(upper, floatFromBits(0x3F7AE148u));
    const float lowerTrigger = multiplyFloat(lower, floatFromBits(0x3F866666u));
    const float averageTrigger = multiplyFloat(upper, floatFromBits(0x3F733333u));
    bool changed = false;
    if ((greater(smoothed, upperTrigger) && tuning > -4) ||
        (greater(average, lowerTrigger) && greater(averageTrigger, average) &&
         tuning > 0 && readInt(0x43C) <= 0 && greater(recent, average))) {
        --tuning;
        const float capped = detail::MinFloat32SecondOnTie(smoothed, upper);
        smoothed = addFloat(multiplyFloat(addFloat(upper, lower),
            services.tables.nativeData.floatValue636920), capped);
        changed = true;
    } else if ((greater(multiplyFloat(lower, floatFromBits(0x3F828F5Cu)), smoothed) &&
                tuning < 4) ||
               (greater(average, lowerTrigger) && greater(averageTrigger, average) &&
                tuning < 0 && readInt(0x43C) <= 0 && greater(average, recent))) {
        ++tuning;
        const float capped = detail::MaxFloat32SecondOnTie(smoothed, lower);
        smoothed = addFloat(multiplyFloat(addFloat(upper, lower),
            services.tables.nativeData.floatValue636920), capped);
        changed = true;
    }
    if (changed) {
        std::memcpy(reinterpret_cast<unsigned char*>(state) + 0x1A8, &tuning,
                    sizeof(tuning));
        writeInt(0x43C, 200);
        smoothed = multiplyFloat(smoothed, services.tables.nativeData.floatValue636920);
        std::uint32_t tuningWord;
        std::memcpy(&tuningWord, &tuning, sizeof(tuningWord));
        InitializePamTuningParameters(
            parameters.sampleRate, parameters.bitRate, parameters.field118Value,
            static_cast<unsigned int>(parameters.profileFlag), parameters.byteOption,
            parameters.channelCount, &tuningWord, state, services);
    }
    const std::int32_t countdown = readInt(0x43C);
    if (countdown > 0)
        writeInt(0x43C, countdown - 1);
    std::memcpy(bits + 0x428, &smoothed, sizeof(smoothed));
}

}  // namespace catb::aac::recovered
