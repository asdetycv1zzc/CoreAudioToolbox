#include "signal_scaling.h"

#include "detail/portable_numeric.h"

#include <cstdint>
#include <cstring>

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(int) == 4);
static_assert(sizeof(float) == 4);

int signedBits(std::uint32_t value) noexcept
{
    return value <= 0x7fffffffu
        ? static_cast<int>(value)
        : -1 - static_cast<int>(~value);
}

float fromBits(std::uint32_t bits) noexcept
{
    float value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

float addScalar(float left, float right) noexcept
{
    /* Retained CPU-specific implementation, intentionally disabled:
#if defined(__GNUC__) && (defined(__i386__) || defined(__x86_64__))
    __asm__ volatile("addss %1, %0" : "+x"(left) : "x"(right));
    return left;
#else
    return _mm_cvtss_f32(_mm_add_ss(_mm_set_ss(left), _mm_set_ss(right)));
#endif
    */
    return detail::AddFloat32(left, right);
}

float multiplyScalar(float left, float right) noexcept
{
    /* Retained CPU-specific implementation, intentionally disabled:
#if defined(__GNUC__) && (defined(__i386__) || defined(__x86_64__))
    __asm__ volatile("mulss %1, %0" : "+x"(left) : "x"(right));
    return left;
#else
    return _mm_cvtss_f32(_mm_mul_ss(_mm_set_ss(left), _mm_set_ss(right)));
#endif
    */
    return detail::MultiplyFloat32(left, right);
}

float divideScalar(float left, float right) noexcept
{
    /* Retained CPU-specific implementation, intentionally disabled:
#if defined(__GNUC__) && (defined(__i386__) || defined(__x86_64__))
    __asm__ volatile("divss %1, %0" : "+x"(left) : "x"(right));
    return left;
#else
    return _mm_cvtss_f32(_mm_div_ss(_mm_set_ss(left), _mm_set_ss(right)));
#endif
    */
    return detail::DivideFloat32(left, right);
}

float maxScalar(float left, float right) noexcept
{
    /* Retained CPU-specific implementation, intentionally disabled:
#if defined(__GNUC__) && (defined(__i386__) || defined(__x86_64__))
    __asm__ volatile("maxss %1, %0" : "+x"(left) : "x"(right));
    return left;
#else
    return _mm_cvtss_f32(_mm_max_ss(_mm_set_ss(left), _mm_set_ss(right)));
#endif
    */
    return detail::MaxFloat32SecondOnTie(left, right);
}

bool orderedGreater(float left, float right) noexcept
{
    /* Retained CPU-specific implementation, intentionally disabled:
#if defined(__GNUC__) && (defined(__i386__) || defined(__x86_64__))
    unsigned char greater;
    __asm__ volatile("comiss %2, %1; seta %0"
                     : "=qm"(greater) : "x"(left), "x"(right) : "cc");
    return greater != 0;
#else
    return _mm_comigt_ss(_mm_set_ss(left), _mm_set_ss(right)) != 0;
#endif
    */
    return left > right;
}

float advanceSample(float sample, float state, float forward, float feedback,
                    bool inputProductFirst) noexcept
{
    const float firstProduct = inputProductFirst
        ? multiplyScalar(forward, sample) : multiplyScalar(feedback, state);
    const float secondProduct = inputProductFirst
        ? multiplyScalar(feedback, state) : multiplyScalar(forward, sample);
    return addScalar(firstProduct, secondProduct);
}

float normalizeValue(bool useGlobalScale, float source, float envelope,
                     float inverseLevel, float levelFloor) noexcept
{
    return useGlobalScale
        ? multiplyScalar(source, inverseLevel)
        : divideScalar(source, addScalar(envelope, levelFloor));
}

int readRuntimeMode(const SampleScalingBindings& bindings)
{
    const int mode = *bindings.runtimeMode;
    return mode == -1 ? bindings.queryRuntimeMode() : mode;
}

}  // namespace

const SampleScalingConstants& NativeSampleScalingConstants() noexcept
{
    static const SampleScalingConstants constants = {
        fromBits(0x0da24260u),
        fromBits(0x3a83126fu),
        fromBits(0x3f800000u),
        fromBits(0x3e199998u),
        fromBits(0x3f59999au),
        fromBits(0xbf800000u),
    };
    return constants;
}

void RescaleBufferByMeasuredLevel(
    float* source,
    float* target,
    int sampleCount,
    const SampleScalingBindings& bindings,
    const SampleScalingConstants& constants)
{
    if (sampleCount == 0)
        return;

    const int initialMode = readRuntimeMode(bindings);
    float measuredLevel;
    if (initialMode <= 0) {
        bindings.prepareSamples(source, 1, target, 1, sampleCount);
        bindings.measurePreparedSamples(target, sampleCount, &measuredLevel);
    } else {
        bindings.prepareAndMeasure(&measuredLevel, target, source, sampleCount);
    }

    measuredLevel = multiplyScalar(measuredLevel, constants.levelMultiplier);
    const int finalMode = readRuntimeMode(bindings);
    if (finalMode > 0 && sampleCount > 0) {
        bindings.scalePreparedSamples(source, target, sampleCount, measuredLevel);
        return;
    }

    const float levelFloor = constants.levelFloor;
    const float inverseLevel = divideScalar(
        constants.scaleNumerator, addScalar(measuredLevel, levelFloor));
    for (long long index = 0; index < sampleCount; index += 4) {
        for (int lane = 0; lane < 4; ++lane) {
            const float envelope = target[index + lane];
            const bool useGlobalScale = orderedGreater(measuredLevel, envelope);
            const float sourceValue = source[index + lane];
            target[index + lane] = normalizeValue(
                useGlobalScale, sourceValue, envelope, inverseLevel, levelFloor);
        }
    }
}

void RescaleBufferByMeasuredLevel(
    float* source,
    float* target,
    int sampleCount,
    const SampleScalingBindings& bindings)
{
    RescaleBufferByMeasuredLevel(
        source, target, sampleCount, bindings, NativeSampleScalingConstants());
}

void SmoothAndNormalizeSamples(
    float* inputSamples,
    float* samples,
    unsigned int sampleCount,
    StridedSamplePreparation prepareSamples,
    const SampleScalingConstants& constants)
{
    if (sampleCount == 0)
        return;

    const int signedCount = signedBits(sampleCount);
    prepareSamples(inputSamples, 1, samples, 1, signedCount);
    const float forward = constants.forwardCoefficient;
    const float feedback = constants.feedbackCoefficient;
    const unsigned int forwardBlockCount = (sampleCount - 1u) / 4u + 1u;

    float state = 0.0f;
    if (signedCount > 0) {
        for (unsigned int block = 0; block < forwardBlockCount; ++block) {
            const unsigned int first = block * 4u;
            for (unsigned int lane = 0; lane < 4u; ++lane) {
                state = advanceSample(samples[first + lane], state, forward,
                                      feedback, lane != 1u);
                samples[first + lane] = state;
            }
        }
    }

    const unsigned int lastBlockStartBits = sampleCount - 4u;
    const bool hasReverseBlocks = lastBlockStartBits < 0x80000000u;
    const unsigned int reverseBlockCount = (lastBlockStartBits + 4u) >> 2;
    for (unsigned int pass = 0; pass < 2u; ++pass) {
        state = 0.0f;
        if (hasReverseBlocks) {
            for (unsigned int block = 0; block < reverseBlockCount; ++block) {
                const long long first = static_cast<long long>(signedCount) - 4LL -
                                        static_cast<long long>(block) * 4LL;
                for (int lane = 3; lane >= 0; --lane) {
                    state = advanceSample(samples[first + lane], state, forward,
                                          feedback, lane != 3);
                    samples[first + lane] = state;
                }
            }
        }

        state = 0.0f;
        if (signedCount > 0) {
            for (unsigned int block = 0; block < forwardBlockCount; ++block) {
                const unsigned int first = block * 4u;
                for (unsigned int lane = 0; lane < 4u; ++lane) {
                    state = advanceSample(samples[first + lane], state, forward,
                                          feedback, false);
                    samples[first + lane] = state;
                }
            }
        }
    }

    float peak = constants.initialPeak;
    state = 0.0f;
    if (hasReverseBlocks) {
        for (unsigned int block = 0; block < reverseBlockCount; ++block) {
            const long long first = static_cast<long long>(signedCount) - 4LL -
                                    static_cast<long long>(block) * 4LL;
            for (int lane = 3; lane >= 0; --lane) {
                state = advanceSample(samples[first + lane], state, forward,
                                      feedback, lane == 2);
                samples[first + lane] = state;
                peak = maxScalar(state, peak);
            }
        }
    }

    peak = multiplyScalar(peak, constants.levelMultiplier);
    const float levelFloor = constants.levelFloor;
    const float scaleNumerator = constants.scaleNumerator;
    const float inverseLevel = divideScalar(
        scaleNumerator, addScalar(peak, levelFloor));
    if (signedCount > 0) {
        for (unsigned int block = 0; block < forwardBlockCount; ++block) {
            const unsigned int first = block * 4u;
            for (unsigned int lane = 0; lane < 4u; ++lane) {
                const float envelope = samples[first + lane];
                const float sourceValue = inputSamples[first + lane];
                const bool useGlobalScale = orderedGreater(peak, envelope);
                samples[first + lane] = normalizeValue(
                    useGlobalScale, sourceValue, envelope, inverseLevel, levelFloor);
            }
        }
    }
}

void SmoothAndNormalizeSamples(
    float* inputSamples,
    float* samples,
    unsigned int sampleCount,
    StridedSamplePreparation prepareSamples)
{
    SmoothAndNormalizeSamples(
        inputSamples, samples, sampleCount, prepareSamples,
        NativeSampleScalingConstants());
}

const PackedSampleProcessingConstants& NativePackedSampleProcessingConstants() noexcept
{
    static const PackedSampleProcessingConstants constants = {
        {fromBits(0x00000000u), fromBits(0x3f59999au),
         fromBits(0x3f59999au), fromBits(0x3f59999au)},
        {0x80000000u, 0x80000000u, 0x80000000u, 0x80000000u},
        {fromBits(0x3b5d2f14u), fromBits(0x3b5d2f14u),
         fromBits(0x3b5d2f14u), fromBits(0x3b5d2f14u)},
        fromBits(0x3a83126fu),
    };
    return constants;
}

#if 0  // Retained SSE packed forward/reverse processing.
void ProcessSamplesForwardAndReverse(
    const float* inputSamples,
    float* sampleBuffer,
    int sampleCount,
    SampleProcessingContinuation continuation,
    const PackedSampleProcessingConstants& constants)
{
    const __m128 stageDecay = _mm_load_ps(constants.stageDecay);
    const __m128i tapBitMask = _mm_load_si128(
        reinterpret_cast<const __m128i*>(constants.tapBitMask));
    const __m128 inputScale = _mm_load_ps(constants.inputScale);

    const __m128 zero = _mm_setzero_ps();
    __m128 stage = zero;
    __m128 shiftedStage = zero;
    __m128 emitted = zero;
    __m128 peak = zero;

    if (sampleCount > 0) {
        const unsigned long long blockCount =
            ((static_cast<unsigned long long>(sampleCount) - 1ull) >> 2) + 1ull;
        for (unsigned long long block = 0; block < blockCount; ++block) {
            const unsigned long long sampleIndex = block * 4ull;
            const __m128 scaledInput = _mm_mul_ps(
                _mm_loadu_ps(&inputSamples[sampleIndex]), inputScale);
            __m128i taps = _mm_andnot_si128(tapBitMask, _mm_castps_si128(scaledInput));
            for (int step = 0; step < 4; ++step) {
                const __m128 decayedStage = _mm_mul_ps(stage, stageDecay);
                shiftedStage = _mm_move_ss(shiftedStage, _mm_castsi128_ps(taps));
                taps = _mm_srli_si128(taps, 4);
                stage = _mm_add_ps(decayedStage, shiftedStage);
                shiftedStage = _mm_castsi128_ps(
                    _mm_shuffle_epi32(_mm_castps_si128(stage), 0x93));
                emitted = _mm_move_ss(emitted, shiftedStage);
                emitted = _mm_castsi128_ps(
                    _mm_shuffle_epi32(_mm_castps_si128(emitted), 0x39));
            }
            _mm_storeu_ps(&sampleBuffer[sampleIndex], emitted);
        }
    }

    const unsigned int wrappedLastBlockIndex = static_cast<unsigned int>(sampleCount) - 4u;
    if ((wrappedLastBlockIndex & 0x80000000u) == 0u) {
        long long blockIndex = static_cast<long long>(wrappedLastBlockIndex);
        do {
            float* const blockSamples = &sampleBuffer[blockIndex];
            __m128 rotatedInput = _mm_mul_ps(_mm_loadu_ps(blockSamples), inputScale);
            for (int step = 0; step < 4; ++step) {
                const __m128 decayedStage = _mm_mul_ps(stage, stageDecay);
                rotatedInput = _mm_castsi128_ps(
                    _mm_shuffle_epi32(_mm_castps_si128(rotatedInput), 0x93));
                emitted = _mm_castsi128_ps(
                    _mm_shuffle_epi32(_mm_castps_si128(emitted), 0x93));
                shiftedStage = _mm_move_ss(shiftedStage, rotatedInput);
                stage = _mm_add_ps(shiftedStage, decayedStage);
                shiftedStage = _mm_castsi128_ps(
                    _mm_shuffle_epi32(_mm_castps_si128(stage), 0x93));
                emitted = _mm_move_ss(emitted, shiftedStage);
            }
            const __m128 adjacentLanes = _mm_castsi128_ps(
                _mm_shuffle_epi32(_mm_castps_si128(emitted), 0x39));
            _mm_storeu_ps(blockSamples, emitted);
            blockIndex -= 4;
            emitted = _mm_max_ps(emitted, adjacentLanes);
            const __m128 oppositeLanes = _mm_castsi128_ps(
                _mm_shuffle_epi32(_mm_castps_si128(emitted), 0x4e));
            emitted = _mm_max_ps(emitted, oppositeLanes);
            peak = _mm_max_ps(peak, emitted);
        } while (blockIndex >= 0);
    }

    const __m128 lowPeak = _mm_move_ss(zero, peak);
    const __m128 peakScale = _mm_load_ss(&constants.peakScale);
    const float peakArgument = _mm_cvtss_f32(_mm_mul_ss(lowPeak, peakScale));
    continuation(inputSamples, sampleBuffer, sampleCount, peakArgument);
}
#endif

void ProcessSamplesForwardAndReverse(
    const float* inputSamples,
    float* sampleBuffer,
    int sampleCount,
    SampleProcessingContinuation continuation,
    const PackedSampleProcessingConstants& constants)
{
    float stage[4] = {};
    float shiftedStage[4] = {};
    float emitted[4] = {};
    float peak[4] = {};

    if (sampleCount > 0) {
        const unsigned long long blockCount =
            ((static_cast<unsigned long long>(sampleCount) - 1ull) >> 2) + 1ull;
        for (unsigned long long block = 0; block < blockCount; ++block) {
            const unsigned long long sampleIndex = block * 4ull;
            float taps[4];
            for (int lane = 0; lane < 4; ++lane) {
                const float scaledInput = detail::MultiplyFloat32(
                    inputSamples[sampleIndex + lane], constants.inputScale[lane]);
                std::uint32_t bits;
                std::memcpy(&bits, &scaledInput, sizeof(bits));
                bits &= ~constants.tapBitMask[lane];
                std::memcpy(&taps[lane], &bits, sizeof(bits));
            }
            for (int step = 0; step < 4; ++step) {
                float decayedStage[4];
                for (int lane = 0; lane < 4; ++lane)
                    decayedStage[lane] = detail::MultiplyFloat32(
                        stage[lane], constants.stageDecay[lane]);
                const float nextTap = taps[0];
                for (int lane = 0; lane < 3; ++lane)
                    taps[lane] = taps[lane + 1];
                taps[3] = 0.0f;
                shiftedStage[0] = nextTap;
                for (int lane = 0; lane < 4; ++lane)
                    stage[lane] = detail::AddFloat32(decayedStage[lane], shiftedStage[lane]);
                const float nextShifted[4] = {
                    stage[3], stage[0], stage[1], stage[2]};
                for (int lane = 0; lane < 4; ++lane)
                    shiftedStage[lane] = nextShifted[lane];
                emitted[0] = shiftedStage[0];
                const float rotatedEmitted[4] = {
                    emitted[1], emitted[2], emitted[3], emitted[0]};
                for (int lane = 0; lane < 4; ++lane)
                    emitted[lane] = rotatedEmitted[lane];
            }
            for (int lane = 0; lane < 4; ++lane)
                sampleBuffer[sampleIndex + lane] = emitted[lane];
        }
    }

    const unsigned int wrappedLastBlockIndex = static_cast<unsigned int>(sampleCount) - 4u;
    if ((wrappedLastBlockIndex & 0x80000000u) == 0u) {
        long long blockIndex = static_cast<long long>(wrappedLastBlockIndex);
        do {
            float rotatedInput[4];
            for (int lane = 0; lane < 4; ++lane)
                rotatedInput[lane] = detail::MultiplyFloat32(
                    sampleBuffer[blockIndex + lane], constants.inputScale[lane]);
            for (int step = 0; step < 4; ++step) {
                float decayedStage[4];
                for (int lane = 0; lane < 4; ++lane)
                    decayedStage[lane] = detail::MultiplyFloat32(
                        stage[lane], constants.stageDecay[lane]);
                const float rotated[4] = {
                    rotatedInput[3], rotatedInput[0], rotatedInput[1], rotatedInput[2]};
                for (int lane = 0; lane < 4; ++lane)
                    rotatedInput[lane] = rotated[lane];
                const float oldEmitted[4] = {
                    emitted[3], emitted[0], emitted[1], emitted[2]};
                for (int lane = 0; lane < 4; ++lane)
                    emitted[lane] = oldEmitted[lane];
                shiftedStage[0] = rotatedInput[0];
                for (int lane = 0; lane < 4; ++lane)
                    stage[lane] = detail::AddFloat32(shiftedStage[lane], decayedStage[lane]);
                const float nextShifted[4] = {
                    stage[3], stage[0], stage[1], stage[2]};
                for (int lane = 0; lane < 4; ++lane)
                    shiftedStage[lane] = nextShifted[lane];
                emitted[0] = shiftedStage[0];
            }
            const float adjacent[4] = {emitted[1], emitted[2], emitted[3], emitted[0]};
            for (int lane = 0; lane < 4; ++lane)
                sampleBuffer[blockIndex + lane] = emitted[lane];
            blockIndex -= 4;
            for (int lane = 0; lane < 4; ++lane)
                emitted[lane] = detail::MaxFloat32SecondOnTie(emitted[lane], adjacent[lane]);
            const float opposite[4] = {emitted[2], emitted[3], emitted[0], emitted[1]};
            for (int lane = 0; lane < 4; ++lane) {
                emitted[lane] = detail::MaxFloat32SecondOnTie(emitted[lane], opposite[lane]);
                peak[lane] = detail::MaxFloat32SecondOnTie(peak[lane], emitted[lane]);
            }
        } while (blockIndex >= 0);
    }

    const float peakArgument = detail::MultiplyFloat32(peak[0], constants.peakScale);
    continuation(inputSamples, sampleBuffer, sampleCount, peakArgument);
}

void ProcessSamplesForwardAndReverse(
    const float* inputSamples,
    float* sampleBuffer,
    int sampleCount,
    SampleProcessingContinuation continuation)
{
    ProcessSamplesForwardAndReverse(
        inputSamples, sampleBuffer, sampleCount, continuation,
        NativePackedSampleProcessingConstants());
}

}  // namespace catb::aac::recovered
