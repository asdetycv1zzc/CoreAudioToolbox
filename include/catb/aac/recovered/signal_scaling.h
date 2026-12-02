#ifndef CATB_AAC_RECOVERED_SIGNAL_SCALING_H
#define CATB_AAC_RECOVERED_SIGNAL_SCALING_H

namespace catb::aac::recovered {

using StridedSamplePreparation = void (*)(float*, int, float*, int, int);

struct SampleScalingConstants {
    float levelFloor;
    float levelMultiplier;
    float scaleNumerator;
    float forwardCoefficient;
    float feedbackCoefficient;
    float initialPeak;
};

struct SampleScalingBindings {
    const int* runtimeMode;
    int (*queryRuntimeMode)();
    StridedSamplePreparation prepareSamples;
    void (*measurePreparedSamples)(float*, int, float*);
    void (*prepareAndMeasure)(float*, float*, float*, int);
    void (*scalePreparedSamples)(float*, float*, int, float);
};

const SampleScalingConstants& NativeSampleScalingConstants() noexcept;

// Original 0x1803FF190. Both runtime-mode reads are independent; -1 invokes
// queryRuntimeMode. A measurement callback must write its level output.
// Positive counts access complete four-float groups, including final padding.
void RescaleBufferByMeasuredLevel(
    float* source,
    float* target,
    int sampleCount,
    const SampleScalingBindings& bindings,
    const SampleScalingConstants& constants);
void RescaleBufferByMeasuredLevel(
    float* source,
    float* target,
    int sampleCount,
    const SampleScalingBindings& bindings);

// Original 0x1803FF490. Preparation remains an explicit algorithm binding.
// The forward passes and final scaling retain complete four-float groups.
void SmoothAndNormalizeSamples(
    float* inputSamples,
    float* samples,
    unsigned int sampleCount,
    StridedSamplePreparation prepareSamples,
    const SampleScalingConstants& constants);
void SmoothAndNormalizeSamples(
    float* inputSamples,
    float* samples,
    unsigned int sampleCount,
    StridedSamplePreparation prepareSamples);

using SampleProcessingContinuation = void (*)(const float*, float*, int, float);

struct PackedSampleProcessingConstants {
    alignas(16) float stageDecay[4];
    alignas(16) unsigned int tapBitMask[4];
    alignas(16) float inputScale[4];
    float peakScale;
};

const PackedSampleProcessingConstants& NativePackedSampleProcessingConstants() noexcept;

// Original 0x1803FF340. State carries from the forward pass to the reverse
// pass. The continuation is called even for zero or negative sample counts.
// Complete four-float accesses require the original padding/storage contract.
void ProcessSamplesForwardAndReverse(
    const float* inputSamples,
    float* sampleBuffer,
    int sampleCount,
    SampleProcessingContinuation continuation,
    const PackedSampleProcessingConstants& constants);
void ProcessSamplesForwardAndReverse(
    const float* inputSamples,
    float* sampleBuffer,
    int sampleCount,
    SampleProcessingContinuation continuation);

}  // namespace catb::aac::recovered

#endif
