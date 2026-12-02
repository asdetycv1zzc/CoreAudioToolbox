#include "aac_lpcm_resampler.h"

#include "detail/portable_numeric.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <new>
#include <utility>

// Retained SSE2-only include and compile-time selection, intentionally disabled:
// #if defined(_M_IX86) || defined(_M_X64) || defined(__i386__) || defined(__x86_64__)
// #include <emmintrin.h>
// #define CATB_AAC_RESAMPLER_SSE2 1
// #endif

namespace catb::aac::recovered {
namespace {

constexpr std::size_t kPhaseCount = 256;
constexpr double kAttenuationDb = 145.0;
constexpr double kTransitionWidth = 0.05;
constexpr double kSafety = 0.001;
constexpr double kPi = 3.14159265358979323846;
constexpr std::size_t kMaximumTapCount = 2000000;

// Modified Bessel I0, matching the source filter's convergent power series.
double besselI0(const double x)
{
    const double halfX = x / 2.0;
    double term = 1.0;
    double sum = 1.0;
    for (int k = 1; ; ++k) {
        const double y = halfX / k;
        term *= y * y;
        const double previous = sum;
        sum += term;
        if (sum == previous)
            return sum;
    }
}

double kaiserBeta(const double attenuationDb)
{
    if (attenuationDb > 50.0)
        return 0.1102 * (attenuationDb - 8.7);
    if (attenuationDb >= 21.0)
        return 0.5842 * std::pow(attenuationDb - 21.0, 0.4) +
               0.07886 * (attenuationDb - 21.0);
    return 0.0;
}

bool designTable(const double inputRate, const double outputRate,
                 std::size_t* const tapsPerPhase,
                 std::int64_t* const windowBase,
                 std::vector<float>* const table)
{
    const double cutoff = std::min(inputRate, outputRate) / 2.0;
    const double stop = cutoff * (1.0 - kSafety);
    const double pass = stop - kTransitionWidth * cutoff;
    const double nyquist = inputRate * static_cast<double>(kPhaseCount) / 2.0;
    if (!(pass > 0.0) || !(stop > pass) || !(stop <= nyquist))
        return false;

    const double normalizedPass = pass / nyquist;
    const double normalizedStop = stop / nyquist;
    const double normalizedCutoff = 0.5 * (normalizedPass + normalizedStop);
    const double omega = kPi * (normalizedStop - normalizedPass);
    const double estimate =
        (kAttenuationDb - 7.95) / (2.285 * omega) + 1.0;
    if (!std::isfinite(estimate) || estimate < 1.0 ||
        estimate > static_cast<double>(kMaximumTapCount))
        return false;

    const std::size_t tapCount =
        static_cast<std::size_t>(std::ceil(estimate));
    const std::size_t phaseTaps =
        (tapCount + kPhaseCount - 1) / kPhaseCount;
    const double beta = kaiserBeta(kAttenuationDb);
    const double inverseI0Beta = 1.0 / besselI0(beta);
    const double midpoint = static_cast<double>(tapCount - 1) / 2.0;

    std::vector<double> coefficients(tapCount);
    for (std::size_t n = 0; n < tapCount; ++n) {
        const double z = static_cast<double>(n) - midpoint;
        const double x = kPi * normalizedCutoff * z;
        const double sinc = x != 0.0 ? std::sin(x) / x : 1.0;
        const double windowArgument = tapCount > 1
            ? 2.0 * z / static_cast<double>(tapCount - 1) : 0.0;
        const double window = besselI0(
            beta * std::sqrt(1.0 - windowArgument * windowArgument)) *
            inverseI0Beta;
        coefficients[n] = normalizedCutoff * sinc * window *
                          static_cast<double>(kPhaseCount);
    }

    const std::int64_t center = static_cast<std::int64_t>(
        std::llround((static_cast<double>(tapCount) - 1.0) / 2.0));
    const std::int64_t centerRows =
        center / static_cast<std::int64_t>(kPhaseCount);
    const std::size_t centerPhase = static_cast<std::size_t>(
        center % static_cast<std::int64_t>(kPhaseCount));
    const std::int64_t base = centerRows -
        static_cast<std::int64_t>(phaseTaps) + 1;

    if (phaseTaps >
        (std::numeric_limits<std::size_t>::max() - centerPhase) / kPhaseCount)
        return false;
    coefficients.resize(phaseTaps * kPhaseCount + centerPhase, 0.0);
    table->assign(phaseTaps * kPhaseCount, 0.0f);
    for (std::size_t phase = 0; phase < kPhaseCount; ++phase) {
        for (std::size_t tap = 0; tap < phaseTaps; ++tap) {
            const std::size_t sourceIndex =
                (phaseTaps - 1 - tap) * kPhaseCount + phase + centerPhase;
            (*table)[phase * phaseTaps + tap] =
                static_cast<float>(coefficients[sourceIndex]);
        }
    }

    *tapsPerPhase = phaseTaps;
    *windowBase = base;
    return true;
}

void dotProduct(const float* const taps, const float* const input,
                const std::size_t count, float* const result)
{
#if 0  // Retained SSE2 dot-product implementation.
    __m128 accumulator = _mm_setzero_ps();
    std::size_t index = 0;
    const std::size_t limit = count - count % 4;
    for (; index < limit; index += 4) {
        accumulator = _mm_add_ps(accumulator,
            _mm_mul_ps(_mm_loadu_ps(taps + index),
                       _mm_loadu_ps(input + index)));
    }
    __m128 shuffled = _mm_shuffle_ps(
        accumulator, accumulator, _MM_SHUFFLE(1, 0, 3, 2));
    __m128 sums = _mm_add_ps(accumulator, shuffled);
    shuffled = _mm_shuffle_ps(sums, sums, _MM_SHUFFLE(2, 3, 0, 1));
    sums = _mm_add_ps(sums, shuffled);
    float value;
    _mm_store_ss(&value, sums);
    for (; index < count; ++index)
        value += taps[index] * input[index];
    *result = value;
#else
    float lanes[4] = {};
    std::size_t index = 0;
    const std::size_t limit = count - count % 4;
    for (; index < limit; index += 4) {
        for (std::size_t lane = 0; lane < 4; ++lane)
            lanes[lane] = detail::AddFloat32(lanes[lane],
                detail::MultiplyFloat32(taps[index + lane], input[index + lane]));
    }
    const float even = detail::AddFloat32(lanes[0], lanes[2]);
    const float odd = detail::AddFloat32(lanes[1], lanes[3]);
    float value = detail::AddFloat32(even, odd);
    for (; index < count; ++index)
        value = detail::AddFloat32(value,
            detail::MultiplyFloat32(taps[index], input[index]));
    *result = value;
#endif
}

}  // namespace

bool AacLpcmResampler::Initialize(
    const double inputSampleRate,
    const double outputSampleRate,
    const std::uint32_t channelCount) noexcept
{
    initialized_ = false;
    failed_ = false;
    identity_ = false;
    inputEnded_ = false;
    tailPadded_ = false;
    finished_ = false;
    channelCount_ = 0;
    inputSampleRate_ = 0.0;
    outputSampleRate_ = 0.0;
    step_ = 0.0;
    phaseCount_ = 0;
    tapsPerPhase_ = 0;
    windowBase_ = 0;
    bufferBaseFrame_ = 0;
    realFramesIn_ = 0;
    outputPosition_ = 0;
    bufferOffsetFrames_ = 0;
    table_.clear();
    buffers_.clear();

    if (!std::isfinite(inputSampleRate) ||
        !std::isfinite(outputSampleRate) ||
        inputSampleRate <= 0.0 || outputSampleRate <= 0.0 ||
        !std::isfinite(inputSampleRate / outputSampleRate) ||
        inputSampleRate / outputSampleRate <= 0.0 ||
        channelCount < 1 || channelCount > 2) {
        failed_ = true;
        return false;
    }

    try {
        channelCount_ = channelCount;
        inputSampleRate_ = inputSampleRate;
        outputSampleRate_ = outputSampleRate;
        step_ = inputSampleRate / outputSampleRate;
        identity_ = inputSampleRate == outputSampleRate;
        if (!identity_) {
            phaseCount_ = kPhaseCount;
            if (!designTable(inputSampleRate, outputSampleRate,
                             &tapsPerPhase_, &windowBase_, &table_)) {
                failed_ = true;
                return false;
            }
            if (windowBase_ > 0 ||
                windowBase_ < -static_cast<std::int64_t>(kMaximumTapCount)) {
                failed_ = true;
                return false;
            }
            buffers_.resize(channelCount_);
            const std::size_t leadingZeros = windowBase_ < 0
                ? static_cast<std::size_t>(-windowBase_) : 0;
            for (auto& buffer : buffers_)
                buffer.assign(leadingZeros, 0.0f);
            bufferBaseFrame_ = windowBase_;
        }
        initialized_ = true;
        failed_ = false;
        return true;
    } catch (...) {
        initialized_ = false;
        failed_ = true;
        table_.clear();
        buffers_.clear();
        return false;
    }
}

bool AacLpcmResampler::Process(
    const float* const* const inputPlanar,
    const std::size_t inputFrames,
    const bool endOfInput,
    float* const* const outputPlanar,
    const std::size_t outputFrameCapacity,
    std::size_t* const inputFramesConsumed,
    std::size_t* const outputFramesProduced) noexcept
{
    if (inputFramesConsumed != nullptr)
        *inputFramesConsumed = 0;
    if (outputFramesProduced != nullptr)
        *outputFramesProduced = 0;
    if (!initialized_ || failed_ || inputFramesConsumed == nullptr ||
        outputFramesProduced == nullptr ||
        (inputFrames != 0 && inputPlanar == nullptr) ||
        (outputFrameCapacity != 0 && outputPlanar == nullptr) ||
        (inputEnded_ && inputFrames != 0))
        return false;
    for (std::uint32_t channel = 0; channel < channelCount_; ++channel) {
        if ((inputFrames != 0 && inputPlanar[channel] == nullptr) ||
            (outputFrameCapacity != 0 && outputPlanar[channel] == nullptr))
            return false;
    }
    if (finished_)
        return inputFrames == 0;

    std::size_t consumed = 0;
    std::size_t produced = 0;
    try {
        if (identity_) {
            const std::size_t count =
                std::min(inputFrames, outputFrameCapacity);
            if (count > static_cast<std::size_t>(
                    std::numeric_limits<std::int64_t>::max() - outputPosition_) ||
                count > std::numeric_limits<std::size_t>::max() / sizeof(float)) {
                failed_ = true;
            } else {
                for (std::uint32_t channel = 0; channel < channelCount_; ++channel) {
                    if (count != 0)
                        std::memcpy(outputPlanar[channel], inputPlanar[channel],
                                    count * sizeof(float));
                }
                consumed = count;
                produced = count;
                outputPosition_ += static_cast<std::int64_t>(count);
                if (endOfInput && consumed == inputFrames)
                    inputEnded_ = true;
                if (inputEnded_)
                    finished_ = true;
            }
        } else {
            if (endOfInput && inputFrames == 0)
                inputEnded_ = true;

            while (produced < outputFrameCapacity) {
                if (outputPosition_ < 0 ||
                    outputPosition_ >= std::numeric_limits<std::int64_t>::max() - 1) {
                    failed_ = true;
                    break;
                }
                const double position =
                    static_cast<double>(outputPosition_) * step_;
                if (!std::isfinite(position) ||
                    position >= static_cast<double>(
                        std::numeric_limits<std::int64_t>::max() -
                        static_cast<std::int64_t>(kMaximumTapCount))) {
                    failed_ = true;
                    break;
                }
                const auto inputIndex = static_cast<std::int64_t>(std::floor(position));
                const double fraction = position - static_cast<double>(inputIndex);
                const double phasePosition = fraction * phaseCount_;
                const std::size_t phase0 =
                    static_cast<std::size_t>(phasePosition);
                const double phaseFraction =
                    phasePosition - static_cast<double>(phase0);
                std::size_t phase1 = phase0 + 1;
                std::int64_t extraShift = 0;
                if (phase1 == phaseCount_) {
                    phase1 = 0;
                    extraShift = 1;
                }

                if (inputEnded_ && inputIndex >= realFramesIn_) {
                    finished_ = true;
                    break;
                }
                const std::int64_t windowStart = inputIndex + windowBase_;
                const std::int64_t windowEnd = windowStart + extraShift +
                    static_cast<std::int64_t>(tapsPerPhase_) - 1;

                bool enoughInput = true;
                for (;;) {
                    const std::int64_t availableEnd = bufferBaseFrame_ +
                        static_cast<std::int64_t>(buffers_[0].size() -
                                                  bufferOffsetFrames_);
                    if (availableEnd > windowEnd)
                        break;
                    if (inputEnded_) {
                        if (!tailPadded_) {
                            const std::size_t padding = tapsPerPhase_ + 1;
                            for (auto& buffer : buffers_)
                                buffer.insert(buffer.end(), padding, 0.0f);
                            tailPadded_ = true;
                            continue;
                        }
                        enoughInput = false;
                        failed_ = true;
                        break;
                    }
                    if (consumed < inputFrames) {
                        if (realFramesIn_ ==
                            std::numeric_limits<std::int64_t>::max()) {
                            failed_ = true;
                            enoughInput = false;
                            break;
                        }
                        for (std::uint32_t channel = 0;
                             channel < channelCount_; ++channel)
                            buffers_[channel].push_back(
                                inputPlanar[channel][consumed]);
                        ++realFramesIn_;
                        ++consumed;
                        if (endOfInput && consumed == inputFrames)
                            inputEnded_ = true;
                        continue;
                    }
                    if (endOfInput) {
                        inputEnded_ = true;
                        continue;
                    }
                    enoughInput = false;
                    break;
                }
                if (!enoughInput) {
                    if (failed_)
                        break;
                    break;
                }

                const std::int64_t base = windowStart - bufferBaseFrame_;
                if (base < 0 || bufferOffsetFrames_ > buffers_[0].size() ||
                    static_cast<std::uint64_t>(base) >
                        buffers_[0].size() - bufferOffsetFrames_) {
                    failed_ = true;
                    break;
                }
                const std::size_t physicalBase = bufferOffsetFrames_ +
                    static_cast<std::size_t>(base);
                const std::size_t tapCount = tapsPerPhase_;
                if (physicalBase + extraShift + tapCount > buffers_[0].size()) {
                    failed_ = true;
                    break;
                }

                const float* const taps0 = table_.data() + phase0 * tapCount;
                const float* const taps1 = table_.data() + phase1 * tapCount;
                for (std::uint32_t channel = 0; channel < channelCount_; ++channel) {
                    const float* const samples0 =
                        buffers_[channel].data() + physicalBase;
                    float sum0 = 0.0f;
                    float sum1 = 0.0f;
                    dotProduct(taps0, samples0, tapCount, &sum0);
                    dotProduct(taps1, samples0 + extraShift, tapCount, &sum1);
                    const double value = static_cast<double>(sum0) +
                        phaseFraction * static_cast<double>(sum1 - sum0);
                    outputPlanar[channel][produced] =
                        static_cast<float>(value);
                }
                ++produced;
                ++outputPosition_;

                const double nextPosition =
                    static_cast<double>(outputPosition_) * step_;
                if (!std::isfinite(nextPosition) ||
                    nextPosition >= static_cast<double>(
                        std::numeric_limits<std::int64_t>::max() -
                        static_cast<std::int64_t>(kMaximumTapCount))) {
                    failed_ = true;
                    break;
                }
                const auto nextInputIndex =
                    static_cast<std::int64_t>(std::floor(nextPosition));
                const std::int64_t releaseUpto = nextInputIndex + windowBase_;
                std::int64_t drop = releaseUpto - bufferBaseFrame_;
                const std::int64_t availableCount = static_cast<std::int64_t>(
                    buffers_[0].size() - bufferOffsetFrames_);
                if (drop > availableCount)
                    drop = availableCount;
                if (drop > 0) {
                    bufferOffsetFrames_ += static_cast<std::size_t>(drop);
                    bufferBaseFrame_ += drop;
                    if (bufferOffsetFrames_ >= 4096) {
                        for (auto& buffer : buffers_) {
                            buffer.erase(buffer.begin(), buffer.begin() +
                                static_cast<std::ptrdiff_t>(bufferOffsetFrames_));
                        }
                        bufferOffsetFrames_ = 0;
                    }
                }
            }

            if (bufferOffsetFrames_ != 0) {
                for (auto& buffer : buffers_) {
                    buffer.erase(buffer.begin(), buffer.begin() +
                        static_cast<std::ptrdiff_t>(bufferOffsetFrames_));
                }
                bufferOffsetFrames_ = 0;
            }
        }
    } catch (...) {
        failed_ = true;
    }

    *inputFramesConsumed = consumed;
    *outputFramesProduced = produced;
    return !failed_;
}

std::uint32_t AacLpcmResampler::ChannelCount() const noexcept
{
    return channelCount_;
}

double AacLpcmResampler::InputSampleRate() const noexcept
{
    return inputSampleRate_;
}

double AacLpcmResampler::OutputSampleRate() const noexcept
{
    return outputSampleRate_;
}

std::uint64_t AacLpcmResampler::OutputFramesProduced() const noexcept
{
    return outputPosition_ < 0 ? 0 : static_cast<std::uint64_t>(outputPosition_);
}

bool AacLpcmResampler::IsDrained() const noexcept
{
    return finished_;
}

}  // namespace catb::aac::recovered
