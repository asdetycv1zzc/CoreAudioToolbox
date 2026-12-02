#ifndef CATB_AAC_RECOVERED_PSYCHOACOUSTIC_KERNELS_H
#define CATB_AAC_RECOVERED_PSYCHOACOUSTIC_KERNELS_H

#include <cstdint>

namespace catb::aac::recovered {

struct ApproximatePowerDbTableBindings {
    const std::uint32_t* mantissaOffsetBits; // Original table: 0x18063F200, 128 DWORDs
    std::uint32_t dbPerOctaveBits;           // Original value: 0x18063F604
};

using PsychoacousticErrorFactory = void* (*)(
    const char* fileName,
    int line,
    const char* functionName,
    const char* format,
    ...);

struct ClampedBandProductBindings {
    float minimumThreshold;
    double energyFloor;
    double termCeiling;
    double accumulatedCeiling;
    float scoreScale;
    PsychoacousticErrorFactory errorFactory;
};

ClampedBandProductBindings NativeClampedBandProductBindings(
    PsychoacousticErrorFactory errorFactory) noexcept;
void* AccumulateClampedBandProduct(
    const float* bandValues,
    const float* bandThreshold,
    int bandWidth,
    float* outMeasure,
    PsychoacousticErrorFactory errorFactory);
void* AccumulateClampedBandProduct(
    const float* bandValues,
    const float* bandThreshold,
    int bandWidth,
    float* outMeasure,
    const ClampedBandProductBindings& bindings);

// Original 411E70: positive PAM selectors use the four-lane metric with
// 411C70's double fallback; nonpositive selectors use 411A50 directly.
void* DispatchPamBandProduct(
    const float* bandValues, const float* bandThreshold, int bandWidth,
    float* outMeasure, PsychoacousticErrorFactory errorFactory,
    std::int32_t cpuSelector);

struct SfbWindowKernelBindings {
    std::uint32_t widthFactorBits;
    std::uint32_t stepNumeratorBits;
    std::uint32_t denominatorOffsetBits;
    std::uint32_t windowBaseBits;
    std::uint32_t windowScaleBits;
    double (*scalarTransform)(double);
};

SfbWindowKernelBindings NativeSfbWindowKernelBindings(
    double (*scalarTransform)(double)) noexcept;
void PopulateSfbWindowSegment(
    int* windowCount,
    float* window,
    const SfbWindowKernelBindings& bindings);

struct LaneBlockMetricTableBindings {
    std::uint32_t levelFloorBits;
    std::uint32_t levelCeilingBits;
    std::uint32_t scoreScaleBits;
};

const LaneBlockMetricTableBindings& NativeLaneBlockMetricTables() noexcept;
void AccumulateLaneBlockMetric(
    const float* samples,
    const float* reference,
    int sampleCount,
    float* result);
void AccumulateLaneBlockMetric(
    const float* samples,
    const float* reference,
    int sampleCount,
    float* result,
    const LaneBlockMetricTableBindings& tables);

int IsNaNBits(double candidate);

struct LimitedEnergyScoreBindings {
    LaneBlockMetricTableBindings laneMetric;
    float guardValue;
    float scoreScale;
    double energyLimit;
    double accumulatedLimit;
    double threshold;
};

LimitedEnergyScoreBindings NativeLimitedEnergyScoreBindings() noexcept;
int AccumulateLimitedEnergyScore(
    const float* samples,
    const float* scaleDivisor,
    int sampleCount,
    float* score);
int AccumulateLimitedEnergyScore(
    const float* samples,
    const float* scaleDivisor,
    int sampleCount,
    float* score,
    const LimitedEnergyScoreBindings& bindings);

const ApproximatePowerDbTableBindings& NativeApproximatePowerDbTables() noexcept;
float ApproximatePowerDb(const float* value);

// value is read as its four-byte little-endian IEEE-754 representation.
float ApproximatePowerDb(
    const float* value,
    const ApproximatePowerDbTableBindings& tables);

}  // namespace catb::aac::recovered

#endif
