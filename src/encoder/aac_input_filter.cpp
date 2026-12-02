#include "aac_input_filter.h"

#include "detail/portable_numeric.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>

namespace catb::aac::recovered {
namespace {

using detail::AddFloat32;
using detail::AddFloat64;
using detail::DivideFloat32;
using detail::DivideFloat64;
using detail::MultiplyFloat32;
using detail::MultiplyFloat64;
using detail::SubtractFloat32;
using detail::SubtractFloat64;

constexpr double kPi = 0x1.921fb54442d18p+1;
constexpr double kSeriesEpsilon = 0x1.2e3b40a0e9b4fp-70;

template <typename T>
T Read(const void* base, const std::size_t offset) noexcept
{
    T value;
    std::memcpy(&value, static_cast<const unsigned char*>(base) + offset,
                sizeof(value));
    return value;
}

double KaiserBeta(const double attenuation) noexcept
{
    if (attenuation > 50.0)
        return MultiplyFloat64(SubtractFloat64(attenuation, 8.7), 0.1102);
    if (attenuation < 21.0)
        return 0.0;
    const double excess = SubtractFloat64(attenuation, 21.0);
    return AddFloat64(std::pow(MultiplyFloat64(excess, 0.5842), 0.4),
                      MultiplyFloat64(excess, 0.07886));
}

double BesselSeries(const double halfArgument) noexcept
{
    double term = 1.0;
    double sum = 1.0;
    std::uint32_t iteration = 1;
    do {
        const double factor = DivideFloat64(halfArgument, iteration++);
        term = MultiplyFloat64(term, MultiplyFloat64(factor, factor));
        sum = AddFloat64(sum, term);
    } while (term >= MultiplyFloat64(sum, kSeriesEpsilon));
    return sum;
}

void BuildCoefficients(const double cutoff, const double transition,
                       const std::size_t tapCount, std::vector<float>& result)
{
    const double attenuation = std::clamp(AddFloat64(
        MultiplyFloat64(MultiplyFloat64(transition, 7.18), tapCount), 7.95),
        20.0, 160.0);
    const double beta = KaiserBeta(attenuation);
    const std::size_t effective = (tapCount & 1u) != 0 ? tapCount : tapCount - 1;
    const double span = static_cast<double>(effective - 1);
    const double center = MultiplyFloat64(span, 0.5);
    const double halfCutoff = DivideFloat64(cutoff, 2.0);
    const double angularCutoff = MultiplyFloat64(halfCutoff, 2.0 * kPi);
    const double denominator = BesselSeries(MultiplyFloat64(beta, 0.5));
    result.resize(tapCount);
    for (std::size_t index = 0; index < tapCount; ++index) {
        double coefficient = 0.0;
        if (index < effective) {
            const double position = static_cast<double>(index);
            const double distance = SubtractFloat64(position, center);
            if (distance == 0.0) {
                coefficient = AddFloat64(halfCutoff, halfCutoff);
            } else {
                const double sinc = DivideFloat64(DivideFloat64(
                    std::sin(MultiplyFloat64(angularCutoff, distance)), kPi),
                    distance);
                const double ratio = DivideFloat64(std::fabs(AddFloat64(
                    SubtractFloat64(AddFloat64(position, position),
                                    static_cast<double>(effective)), 1.0)), span);
                const double windowArgument = std::sqrt(SubtractFloat64(
                    1.0, MultiplyFloat64(ratio, ratio)));
                const double numerator = BesselSeries(MultiplyFloat64(
                    MultiplyFloat64(windowArgument, beta), 0.5));
                coefficient = MultiplyFloat64(sinc,
                    DivideFloat64(numerator, denominator));
            }
        }
        result[tapCount - index - 1] = MultiplyFloat32(
            static_cast<float>(coefficient), 0.99f);
    }
}

float SerialDot(const float* input, const float* kernel,
                const std::size_t tapCount) noexcept
{
    float sum = 0.0f;
    for (std::size_t tap = 0; tap < tapCount; ++tap)
        sum = AddFloat32(MultiplyFloat32(input[tap], kernel[tap]), sum);
    return sum;
}

float GroupedDot(const float* input, const float* kernel,
                 const std::size_t tapCount) noexcept
{
    float sum = 0.0f;
    std::size_t tap = 0;
    // 555D0 groups four products with three fused operations, then rounds
    // the addition to the running sum separately.
    for (; tap + 3 < tapCount; tap += 4) {
        float group = MultiplyFloat32(input[tap + 3], kernel[tap + 3]);
        group = std::fma(input[tap + 1], kernel[tap + 1], group);
        group = std::fma(input[tap + 2], kernel[tap + 2], group);
        group = std::fma(input[tap], kernel[tap], group);
        sum = AddFloat32(group, sum);
    }
    for (; tap < tapCount; ++tap)
        sum = AddFloat32(MultiplyFloat32(input[tap], kernel[tap]), sum);
    return sum;
}

float FourLaneDot(const float* input, const float* kernel,
                  const std::size_t tapCount) noexcept
{
    float lanes[4] = {};
    for (std::size_t tap = 0; tap < tapCount; ++tap) {
        const std::size_t lane = tap & 3u;
        lanes[lane] = AddFloat32(MultiplyFloat32(input[tap], kernel[tap]),
                                 lanes[lane]);
    }
    return AddFloat32(AddFloat32(lanes[0], lanes[1]),
                      AddFloat32(lanes[2], lanes[3]));
}

void Convolve(const float* input, const float* kernel,
              const std::size_t tapCount, float* output,
              const std::size_t outputCount) noexcept
{
    if (outputCount == 0)
        return;
    // 11810 dispatches all but the final valid window to 555D0. That helper
    // reserves one more scalar output and aligns its 16/8-output batches.
    const std::size_t fullCount = outputCount - 1;
    const std::size_t prefix = fullCount == 0 ? 0 : std::min(
        (4u - ((reinterpret_cast<std::uintptr_t>(output) >> 2) & 3u)) & 3u,
        fullCount - 1);
    const std::size_t groupedEnd = prefix +
        (fullCount == 0 ? 0 : (fullCount - 1 - prefix) / 8u * 8u);
    for (std::size_t index = 0; index < fullCount; ++index) {
        output[index] = index >= prefix && index < groupedEnd
            ? GroupedDot(input + index, kernel, tapCount)
            : SerialDot(input + index, kernel, tapCount);
    }
    output[fullCount] = FourLaneDot(input + fullCount, kernel, tapCount);
}

}  // namespace

bool AacInputFilter::Initialize(const void* const channelRecords,
                                const std::uint32_t channelCount,
                                const std::uint32_t sampleRate) noexcept
{
    channelCount_ = 0;
    tapCount_ = 0;
    delayFrames_ = 0;
    coefficients_ = {};
    history_ = {};
    if (channelRecords == nullptr || channelCount < 1 || channelCount > 2 ||
        sampleRate == 0)
        return false;

    float narrowest = std::numeric_limits<float>::max();
    std::uint32_t selected = 0;
    for (std::uint32_t channel = 0; channel < channelCount; ++channel) {
        const std::size_t row = channel * 0x30u;
        const float low = Read<float>(channelRecords, row + 0x1c);
        const float high = Read<float>(channelRecords, row + 0x20);
        const float width = SubtractFloat32(high, low);
        if (low > 0.0f && high > 0.0f && width < narrowest) {
            selected = channel;
            narrowest = width;
        }
    }
    channelCount_ = channelCount;
    if (narrowest == std::numeric_limits<float>::max())
        return true;
    const float rate = static_cast<float>(sampleRate);
    const float halfRate = MultiplyFloat32(rate, 0.5f);
    const double transition = DivideFloat32(narrowest, halfRate);
    const double attenuation = std::clamp(static_cast<double>(Read<float>(
        channelRecords, selected * 0x30u + 0x24)), 20.0, 160.0);
    const double count = AddFloat64(DivideFloat64(
        SubtractFloat64(attenuation, 7.95),
        MultiplyFloat64(transition, 7.18)), 1.0);
    if (!std::isfinite(count) || count < 2.0 || count >= 1025.0)
        return false;
    const std::size_t taps = static_cast<std::size_t>(count);
    try {
        for (std::uint32_t channel = 0; channel < channelCount; ++channel) {
            const std::size_t row = channel * 0x30u;
            const float low = Read<float>(channelRecords, row + 0x1c);
            const float high = Read<float>(channelRecords, row + 0x20);
            if (low > 0.0f || high > 0.0f) {
                const double cutoff = DivideFloat32(AddFloat32(high, low), rate);
                const double channelTransition = DivideFloat32(
                    std::fabs(SubtractFloat32(high, low)), halfRate);
                BuildCoefficients(cutoff, channelTransition, taps,
                                  coefficients_[channel]);
            }
            history_[channel].assign(2u * taps - 1u, 0.0f);
        }
    } catch (...) {
        return false;
    }
    tapCount_ = taps;
    const std::size_t effective = (taps & 1u) != 0 ? taps : taps - 1;
    delayFrames_ = static_cast<std::size_t>(AddFloat32(MultiplyFloat32(
        SubtractFloat32(static_cast<float>(effective), 1.0f), 0.5f), 0.5f));
    return true;
}

bool AacInputFilter::ProcessBlock(const float* const* input, float* const* output,
                                  const std::size_t frameCount) noexcept
{
    if (channelCount_ == 0 || input == nullptr || output == nullptr ||
        (Enabled() && frameCount < tapCount_ - 1))
        return false;
    for (std::uint32_t channel = 0; channel < channelCount_; ++channel) {
        if (input[channel] == nullptr || output[channel] == nullptr ||
            input[channel] == output[channel])
            return false;
    }
    for (std::uint32_t channel = 0; channel < channelCount_; ++channel) {
        if (!Enabled()) {
            std::memcpy(output[channel], input[channel], frameCount * sizeof(float));
            continue;
        }
        const std::size_t retained = tapCount_ - 1;
        auto& history = history_[channel];
        const auto& kernel = coefficients_[channel];
        if (kernel.empty()) {
            const std::size_t delay = retained / 2;
            std::memcpy(output[channel], history.data(), delay * sizeof(float));
            std::memcpy(output[channel] + delay, input[channel],
                        (frameCount - delay) * sizeof(float));
            std::memcpy(history.data(), input[channel] + frameCount - delay,
                        delay * sizeof(float));
        } else {
            std::memcpy(history.data() + retained, input[channel],
                        retained * sizeof(float));
            Convolve(history.data(), kernel.data(), tapCount_, output[channel],
                     retained);
            Convolve(input[channel], kernel.data(), tapCount_,
                     output[channel] + retained, frameCount - retained);
            std::memcpy(history.data(), input[channel] + frameCount - retained,
                        retained * sizeof(float));
        }
    }
    return true;
}

}  // namespace catb::aac::recovered
