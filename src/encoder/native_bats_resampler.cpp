#include "native_bats_resampler.h"

#include "detail/portable_numeric.h"

#include <algorithm>
#include <cfloat>
#include <cfenv>
#include <cmath>
#include <cstring>
#include <limits>
#include <list>
#include <map>
#include <mutex>
#include <stdexcept>
#include <utility>

namespace catb::aac::recovered {
namespace {

using detail::AddFloat32;
using detail::AddFloat64;
using detail::DivideFloat64;
using detail::MultiplyFloat32;
using detail::MultiplyFloat64;
using detail::SubtractFloat32;
using detail::SubtractFloat64;

constexpr std::size_t kPhases = 512;
constexpr std::size_t kMaximumCoefficients = 2000000;
constexpr double kPi = 0x1.921fb54442d18p+1;

// NativeBesselI0 (5A2500), including its two polynomial evaluation orders.
double BesselI0(const double value)
{
    const double magnitude = std::fabs(value);
#if FLT_EVAL_METHOD == 0
    // Binary64 evaluation retains each unfused native rounding point.
    if (magnitude < 3.75) {
        const double ratio = value / 3.75;
        const double square = ratio * ratio;
        double product = square * 0.0045813;
        double result = product + 0.0360768;
        product = result * square;
        result = product + 0.2659732;
        product = result * square;
        result = product + 1.2067492;
        product = result * square;
        result = product + 3.0899424;
        product = result * square;
        result = product + 3.5156229;
        product = result * square;
        return product + 1.0;
    }
    const double ratio = 3.75 / magnitude;
    const double exponential = std::exp(magnitude);
    const double root = std::sqrt(magnitude);
    const double factor = exponential / root;
    double product = ratio * 0.00392377;
    double result = product - 0.01647633;
    product = result * ratio;
    result = product + 0.02635537;
    product = result * ratio;
    result = product - 0.02057706;
    product = result * ratio;
    result = product + 0.00916281;
    product = result * ratio;
    result = product - 0.00157565;
    product = result * ratio;
    result = product + 0.00225319;
    product = result * ratio;
    result = product + 0.01328592;
    product = result * ratio;
    result = product + 0.39894228;
    return result * factor;
#else
    if (magnitude < 3.75) {
        const double ratio = DivideFloat64(value, 3.75);
        const double square = MultiplyFloat64(ratio, ratio);
        double result = AddFloat64(MultiplyFloat64(square, 0.0045813), 0.0360768);
        result = AddFloat64(MultiplyFloat64(result, square), 0.2659732);
        result = AddFloat64(MultiplyFloat64(result, square), 1.2067492);
        result = AddFloat64(MultiplyFloat64(result, square), 3.0899424);
        result = AddFloat64(MultiplyFloat64(result, square), 3.5156229);
        return AddFloat64(MultiplyFloat64(result, square), 1.0);
    }
    const double ratio = DivideFloat64(3.75, magnitude);
    const double factor = DivideFloat64(std::exp(magnitude), std::sqrt(magnitude));
    double result = SubtractFloat64(MultiplyFloat64(ratio, 0.00392377), 0.01647633);
    result = AddFloat64(MultiplyFloat64(result, ratio), 0.02635537);
    result = SubtractFloat64(MultiplyFloat64(result, ratio), 0.02057706);
    result = AddFloat64(MultiplyFloat64(result, ratio), 0.00916281);
    result = SubtractFloat64(MultiplyFloat64(result, ratio), 0.00157565);
    result = AddFloat64(MultiplyFloat64(result, ratio), 0.00225319);
    result = AddFloat64(MultiplyFloat64(result, ratio), 0.01328592);
    result = AddFloat64(MultiplyFloat64(result, ratio), 0.39894228);
    return MultiplyFloat64(result, factor);
#endif
}

const std::vector<float>& GetBatsKaiserWindow(const std::size_t windowLength)
{
    // Native 5A2280 retains windows by count and attenuation; BATS fixes attenuation at 120.
    static std::mutex mutex;
    static std::map<std::size_t, std::vector<float>> windows;
    const std::lock_guard<std::mutex> lock(mutex);
    const auto existing = windows.find(windowLength);
    if (existing != windows.end())
        return existing->second;

    const double windowCenter = static_cast<double>((windowLength - 1) >> 1);
    const double beta = MultiplyFloat64(SubtractFloat64(120.0, 8.7), 0.1102);
    const double inverseBessel = DivideFloat64(1.0, BesselI0(beta));
    std::vector<float> window(windowLength + 1, 0.0f);
    for (std::size_t index = 0; index < windowLength; ++index) {
        const double ratio = DivideFloat64(SubtractFloat64(
            static_cast<double>(index), windowCenter), windowCenter);
        const double argument = MultiplyFloat64(std::sqrt(SubtractFloat64(
            1.0, MultiplyFloat64(ratio, ratio))), beta);
        window[index + 1] = static_cast<float>(MultiplyFloat64(
            BesselI0(argument), inverseBessel));
    }
    return windows.emplace(windowLength, std::move(window)).first->second;
}

std::vector<float> BuildPhaseTable(const std::size_t taps, const double cutoff)
{
    const std::size_t length = taps * kPhases;
    const auto& window = GetBatsKaiserWindow(length - 1);

    const double center = MultiplyFloat64(static_cast<double>(length), 0.5);
    const double angularStep = DivideFloat64(kPi, static_cast<double>(kPhases));
    const double omega = MultiplyFloat64(angularStep, cutoff);
    std::vector<float> kernel(length + 1, 0.0f);
    if (taps < 128) {
        const double cosine = std::cos(omega);
        const double recurrence = AddFloat64(cosine, cosine);
        double previous = MultiplyFloat64(std::sin(MultiplyFloat64(
            MultiplyFloat64(SubtractFloat64(-2.0, center), angularStep), cutoff)),
            cutoff);
        double current = MultiplyFloat64(std::sin(MultiplyFloat64(
            MultiplyFloat64(SubtractFloat64(-1.0, center), angularStep), cutoff)),
            cutoff);
        for (std::size_t index = 0; index < length; ++index) {
            const double next = SubtractFloat64(
                MultiplyFloat64(current, recurrence), previous);
            const double denominator = MultiplyFloat64(SubtractFloat64(
                static_cast<double>(index), center), omega);
            kernel[index] = static_cast<float>(DivideFloat64(MultiplyFloat64(
                static_cast<double>(window[index]), next), denominator));
            previous = current;
            current = next;
        }
    } else {
        for (std::size_t index = 0; index < length; ++index) {
            const double angle = MultiplyFloat64(SubtractFloat64(
                static_cast<double>(index), center), omega);
            const double numerator = MultiplyFloat64(MultiplyFloat64(
                std::sin(angle), cutoff), static_cast<double>(window[index]));
            kernel[index] = static_cast<float>(DivideFloat64(numerator, angle));
        }
    }
    kernel[0] = 0.0f;
    kernel[length / 2] = static_cast<float>(cutoff);
    kernel[length] = 0.0f;

    std::vector<float> result((kPhases + 1) * taps);
    for (std::size_t phase = 0; phase <= kPhases; ++phase) {
        for (std::size_t tap = 0; tap < taps; ++tap)
            result[phase * taps + tap] = kernel[kPhases - phase + tap * kPhases];
    }
    return result;
}

std::shared_ptr<const std::vector<float>> GetBatsPhaseTable(
    const std::size_t taps, const double cutoff)
{
    struct Entry {
        std::size_t taps;
        double cutoff;
        int rounding;
        std::shared_ptr<const std::vector<float>> table;
    };
    constexpr std::size_t maximumCachedCoefficients = 2 * 1024 * 1024;
    constexpr std::size_t maximumCachedTables = 16;
    static std::mutex mutex;
    static std::list<Entry> tables;
    static std::size_t cachedCoefficients = 0;
    const int rounding = std::fegetround();
    const auto find = [&] {
        return std::find_if(tables.begin(), tables.end(), [&](const Entry& entry) {
            return entry.taps == taps && entry.cutoff == cutoff &&
                   entry.rounding == rounding;
        });
    };
    {
        const std::lock_guard<std::mutex> lock(mutex);
        const auto existing = find();
        if (existing != tables.end()) {
            tables.splice(tables.begin(), tables, existing);
            return tables.front().table;
        }
    }

    auto table = std::make_shared<const std::vector<float>>(BuildPhaseTable(taps, cutoff));
    const std::lock_guard<std::mutex> lock(mutex);
    const auto existing = find();
    if (existing != tables.end()) {
        tables.splice(tables.begin(), tables, existing);
        return tables.front().table;
    }
    // Eviction bounds retained storage; live resamplers retain their own shared ownership.
    while (!tables.empty() && (tables.size() >= maximumCachedTables ||
           cachedCoefficients + table->size() > maximumCachedCoefficients)) {
        cachedCoefficients -= tables.back().table->size();
        tables.pop_back();
    }
    tables.push_front({taps, cutoff, rounding, table});
    cachedCoefficients += table->size();
    return table;
}

void CheckFrameCount(const std::size_t frames)
{
    if (frames > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max()))
        throw std::length_error("Native SRC frame count exceeds the native range");
}

}  // namespace

NativeBatsResampler::NativeBatsResampler(
    const double inputRate, const double outputRate, const std::uint32_t channels)
    : channels_(channels), step_(DivideFloat64(inputRate, outputRate)),
      inverseStep_(DivideFloat64(1.0, step_))
{
    if (!std::isfinite(inputRate) || !std::isfinite(outputRate) ||
        !(inputRate > 0.0) || !(outputRate > 0.0) ||
        !std::isfinite(step_) || !(step_ > 0.0) ||
        !std::isfinite(inverseStep_) || channels < 1 || channels > 2)
        throw std::invalid_argument("Native BATS SRC requires valid rates and one or two channels");
    const double ratio = std::max(step_, 1.0);
    const double estimate = std::ceil(MultiplyFloat64(ratio, 88.2));
    if (estimate > static_cast<double>(kMaximumCoefficients / (kPhases + 1) - 15))
        throw std::length_error("Native BATS SRC filter exceeds the resource limit");
    taps_ = (static_cast<std::size_t>(estimate) + 15) & ~std::size_t(15);
    const double cutoff = MultiplyFloat64(0.91, DivideFloat64(1.0, ratio));
    table_ = GetBatsPhaseTable(taps_, cutoff);
    capacity_ = std::max(taps_, std::size_t(96)) +
        static_cast<std::size_t>(MultiplyFloat64(step_, 4096.0));
    buffered_ = taps_ / 2 - 1;
    buffers_.assign(channels_, std::vector<float>(capacity_, 0.0f));
}

std::size_t NativeBatsResampler::InputFramesNeeded(const std::size_t outputFrames) const
{
    CheckFrameCount(outputFrames);
    if (outputFrames == 0)
        return 0;
    double count = SubtractFloat64(MultiplyFloat64(
        static_cast<double>(outputFrames), step_), static_cast<double>(buffered_));
    count = AddFloat64(count, position_);
    count = std::ceil(AddFloat64(count, static_cast<double>(taps_ - 1)));
    if (count > static_cast<double>(std::numeric_limits<std::int32_t>::max()))
        throw std::length_error("Native SRC input request exceeds the native range");
    return count > 0.0 ? static_cast<std::size_t>(count) : 0;
}

std::size_t NativeBatsResampler::OutputFramesAvailable(const std::size_t inputFrames) const
{
    CheckFrameCount(inputFrames);
    double count = SubtractFloat64(static_cast<double>(buffered_ + inputFrames),
                                  static_cast<double>(taps_ - 1));
    count = MultiplyFloat64(SubtractFloat64(count, position_), inverseStep_);
    count = std::floor(AddFloat64(std::max(count, 0.0), 1e-10));
    if (count > static_cast<double>(std::numeric_limits<std::int32_t>::max()))
        throw std::length_error("Native SRC output availability exceeds the native range");
    return static_cast<std::size_t>(count);
}

void NativeBatsResampler::Admit(std::size_t& inputFrames, std::size_t& outputFrames) const
{
    const std::size_t needed = InputFramesNeeded(outputFrames);
    const std::size_t available = OutputFramesAvailable(inputFrames);
    if (needed < inputFrames)
        inputFrames = needed;
    else if (available < outputFrames)
        outputFrames = available;
}

void NativeBatsResampler::Append(const float* const input, const std::size_t frames)
{
    if (frames > capacity_ - buffered_)
        throw std::length_error("Native SRC input buffer is full");
    for (std::size_t frame = 0; frame < frames; ++frame) {
        for (std::uint32_t channel = 0; channel < channels_; ++channel)
            buffers_[channel][buffered_ + frame] = input[frame * channels_ + channel];
    }
    buffered_ += frames;
}

void NativeBatsResampler::Apply(float* const output, const std::size_t frames)
{
    for (std::size_t frame = 0; frame < frames; ++frame) {
        const std::size_t integerPosition = static_cast<std::size_t>(position_);
        const double phasePosition = MultiplyFloat64(SubtractFloat64(
            position_, static_cast<double>(integerPosition)), static_cast<double>(kPhases));
        const std::size_t phase = static_cast<std::size_t>(phasePosition);
        const double fraction = SubtractFloat64(phasePosition, static_cast<double>(phase));
        const float* const first = table_->data() + phase * taps_;
        const float* const second = first + taps_;
        const auto interpolate = [this, fraction](const float sum0, const float sum1) {
            const float difference = SubtractFloat32(sum1, sum0);
            // 59B890 uses float interpolation for mono, double for a stereo pair.
            return channels_ == 1
                ? AddFloat32(MultiplyFloat32(static_cast<float>(fraction), difference), sum0)
                : static_cast<float>(AddFloat64(MultiplyFloat64(
                    static_cast<double>(difference), fraction), static_cast<double>(sum0)));
        };
#if FLT_EVAL_METHOD == 0
        if (channels_ == 2) {
            const float* const left = buffers_[0].data() + integerPosition;
            const float* const right = buffers_[1].data() + integerPosition;
            float left0 = 0.0f, left1 = 0.0f;
            float right0 = 0.0f, right1 = 0.0f;
            for (std::size_t tap = 0; tap < taps_; ++tap) {
                const float coefficient0 = first[tap];
                const float coefficient1 = second[tap];
                const float sampleLeft = left[tap];
                const float sampleRight = right[tap];
                const float productLeft0 = sampleLeft * coefficient0;
                const float productLeft1 = sampleLeft * coefficient1;
                const float productRight0 = sampleRight * coefficient0;
                const float productRight1 = sampleRight * coefficient1;
                left0 = left0 + productLeft0;
                left1 = left1 + productLeft1;
                right0 = right0 + productRight0;
                right1 = right1 + productRight1;
            }
            output[frame * 2] = interpolate(left0, left1);
            output[frame * 2 + 1] = interpolate(right0, right1);
        } else
#endif
        {
            for (std::uint32_t channel = 0; channel < channels_; ++channel) {
                const float* const input = buffers_[channel].data() + integerPosition;
                float sum0 = 0.0f;
                float sum1 = 0.0f;
                for (std::size_t tap = 0; tap < taps_; ++tap) {
#if FLT_EVAL_METHOD == 0
                    // Native scalar sums retain each ordered binary32 step in registers.
                    const float sample = input[tap];
                    const float product0 = sample * first[tap];
                    const float product1 = sample * second[tap];
                    sum0 = sum0 + product0;
                    sum1 = sum1 + product1;
#else
                    sum0 = AddFloat32(sum0, MultiplyFloat32(input[tap], first[tap]));
                    sum1 = AddFloat32(sum1, MultiplyFloat32(input[tap], second[tap]));
#endif
                }
                output[frame * channels_ + channel] = interpolate(sum0, sum1);
            }
        }
        position_ = AddFloat64(position_, step_);
    }
}

void NativeBatsResampler::Compact()
{
    const std::size_t consumed = static_cast<std::size_t>(position_);
    if (consumed > buffered_)
        throw std::runtime_error("Native SRC consumed beyond its buffered input");
    buffered_ -= consumed;
    for (auto& buffer : buffers_)
        std::memmove(buffer.data(), buffer.data() + consumed, buffered_ * sizeof(float));
    position_ = SubtractFloat64(position_, static_cast<double>(consumed));
}

std::size_t NativeBatsResampler::ProcessInterleaved(
    const float* const input, const std::size_t inputFrames,
    float* const output, const std::size_t outputFrames)
{
    CheckFrameCount(inputFrames);
    CheckFrameCount(outputFrames);
    if ((inputFrames != 0 && (input == nullptr || finished_)) ||
        (outputFrames != 0 && output == nullptr) ||
        inputFrames > InputFramesNeeded(outputFrames))
        throw std::invalid_argument("Invalid native SRC input or output request");
    std::size_t admittedInput = inputFrames;
    std::size_t admittedOutput = outputFrames;
    Admit(admittedInput, admittedOutput);
    std::size_t consumed = 0;
    std::size_t produced = 0;
    while (produced < admittedOutput) {
        std::size_t take = std::min(admittedInput - consumed, capacity_ - buffered_);
        std::size_t count = admittedOutput - produced;
        Admit(take, count);
        if (take != 0)
            Append(input + consumed * channels_, take);
        consumed += take;
        if (count == 0)
            break;
        Apply(output + produced * channels_, count);
        produced += count;
        Compact();
    }
    const std::size_t remaining = inputFrames - consumed;
    if (remaining != 0) {
        if (remaining > InputFramesNeeded(1))
            throw std::runtime_error("Native SRC retained input exceeds its next-frame request");
        Append(input + consumed * channels_, remaining);
    }
    return produced;
}

void NativeBatsResampler::FinishInput()
{
    if (finished_)
        return;
    const std::size_t tail = std::min(taps_ / 2 + (step_ > 1.0 ? 1u : 0u),
                                      capacity_ - buffered_);
    for (auto& buffer : buffers_)
        std::fill_n(buffer.data() + buffered_, tail, 0.0f);
    buffered_ += tail;
    finished_ = true;
}

}  // namespace catb::aac::recovered
