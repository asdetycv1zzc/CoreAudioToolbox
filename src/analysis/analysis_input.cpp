#include "analysis_input.h"

#include <cfloat>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <new>

namespace catb::aac::recovered {

struct OwnedAnalysisInputChannel {
    AnalysisInputChannel* channel = nullptr;
    AnalysisInputRing* ring = nullptr;
    float* ringSamples = nullptr;
    float* samples = nullptr;
    float* transformed = nullptr;
    float* alternateTransformed = nullptr;
    float* segmentInputStorage = nullptr;
    float* plane1e0 = nullptr;
    float* plane1e0Allocation = nullptr;
    float* plane228 = nullptr;
    float* plane228Allocation = nullptr;
    AnalysisInputDecisionState* decision = nullptr;
};

namespace {

constexpr std::size_t kAlignment = 16;
constexpr std::uint32_t kReadOffset = 1088;
constexpr std::size_t kFrameBytes = kAnalysisInputSamples * sizeof(float);

float fromBits(std::uint32_t bits) noexcept
{
    float value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

double doubleFromBits(std::uint64_t bits) noexcept
{
    double value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

float add(float first, float second) noexcept
{
    volatile float value = first + second;
    return value;
}

float subtract(float first, float second) noexcept
{
    volatile float value = first - second;
    return value;
}

float multiply(float first, float second) noexcept
{
    volatile float value = first * second;
    return value;
}

float absolute(float value) noexcept
{
    std::uint32_t bits;
    std::memcpy(&bits, &value, sizeof(bits));
    bits &= 0x7fffffffU;
    return fromBits(bits);
}

// MAXSS(first, second) / MINSS(first, second), including the second operand
// on ties. The supported numerical domain contains finite sample arithmetic.
float maximum(float first, float second) noexcept
{
    return first > second ? first : second;
}

float minimum(float first, float second) noexcept
{
    return first < second ? first : second;
}

template <class T>
T* allocate(std::size_t bytes, bool clear = false) noexcept
{
    // 5FD2E8 reserves a back-pointer and alignment slack before the samples.
    constexpr std::size_t overhead = sizeof(void*) + kAlignment - 1u;
    if (bytes > std::numeric_limits<std::size_t>::max() - overhead)
        return nullptr;
    void* const base = std::malloc(bytes + overhead);
    if (base == nullptr)
        return nullptr;
    const std::uintptr_t address =
        (reinterpret_cast<std::uintptr_t>(base) + overhead) &
        ~static_cast<std::uintptr_t>(kAlignment - 1u);
    auto* const allocation = reinterpret_cast<unsigned char*>(address);
    std::memcpy(allocation - sizeof(void*), &base, sizeof(base));
    T* const objects = ::new (static_cast<void*>(allocation)) T[bytes / sizeof(T)];
    if (clear)
        std::memset(objects, 0, bytes);
    return objects;
}

#if 0  // Retained fixed-modulo experiment; not the native allocation contract.
template <class T>
T* allocateWithModulo32(std::size_t bytes, std::uintptr_t modulo32,
                         T** allocationBase, bool clear = false) noexcept
{
    if (allocationBase == nullptr || modulo32 > 31u ||
        modulo32 % alignof(T) != 0u)
        return nullptr;
    void* const allocation = ::operator new(
        bytes + 31u, std::align_val_t{kAlignment}, std::nothrow);
    if (allocation == nullptr) {
        *allocationBase = nullptr;
        return nullptr;
    }
    const std::uintptr_t base = reinterpret_cast<std::uintptr_t>(allocation);
    const std::uintptr_t offset = (modulo32 - (base & 31u)) & 31u;
    T* const result = reinterpret_cast<T*>(base + offset);
    *allocationBase = static_cast<T*>(allocation);
    if (clear)
        std::memset(result, 0, bytes);
    return result;
}
#endif

bool validPowerModulo(std::int32_t modulo) noexcept
{
    return modulo == -1 || modulo == 0 || modulo == 16;
}

float* allocatePowerPlane(std::int32_t measuredModulo,
                          float** allocationBase) noexcept
{
    // Only explicit replay reserves slack; ordinary allocations retain 5FD2E8.
    *allocationBase = allocate<float>(
        kFrameBytes + (measuredModulo == -1 ? 0U : 32U), true);
    if (*allocationBase == nullptr || measuredModulo == -1)
        return *allocationBase;
    const auto address = reinterpret_cast<std::uintptr_t>(*allocationBase);
    const auto offset = (static_cast<std::uintptr_t>(measuredModulo) - address) & 31U;
    return *allocationBase + offset / sizeof(float);
}

template <class T>
void release(T* allocation) noexcept
{
    if (allocation == nullptr)
        return;
    // 5FD2CC recovers the raw base immediately before the aligned pointer.
    const std::uintptr_t header =
        (reinterpret_cast<std::uintptr_t>(allocation) &
         ~static_cast<std::uintptr_t>(sizeof(void*) - 1u)) - sizeof(void*);
    void* base;
    std::memcpy(&base, reinterpret_cast<const void*>(header), sizeof(base));
    std::free(base);
}

void destroy(OwnedAnalysisInputChannel* owner) noexcept
{
    if (owner == nullptr)
        return;
    release(owner->ringSamples);
    release(owner->ring);
    release(owner->samples);
    if (owner->alternateTransformed != owner->transformed)
        release(owner->alternateTransformed);
    release(owner->transformed);
    release(owner->segmentInputStorage);
    release(owner->plane1e0Allocation);
    release(owner->plane228Allocation);
    release(owner->decision);
    release(owner->channel);
    delete owner;
}

void initializePrefix(AnalysisInputChannel& channel,
                      const AnalysisInputChannelConfiguration& configuration) noexcept
{
    // The enclosing 3F9DC0 clears the complete 0x290 channel before 412450.
    std::memset(&channel, 0, sizeof(channel));
    const std::uint32_t coefficientBits[8] = {
        0x3efc432dU, 0xc09c1899U, 0x410471b5U, 0xc0791a5fU,
        0xbe0708dfU, 0x3e0854ffU, 0x3e0854ffU, 0xbe0708dfU};
    for (std::size_t index = 0; index < 4; ++index) {
        channel.primaryCoefficients[index] = fromBits(coefficientBits[index]);
        channel.secondaryCoefficients[index] = fromBits(coefficientBits[index + 4]);
        channel.pcmHistory[index] = fromBits(0x41200000U);
    }
    for (float& value : channel.envelopeHistory)
        value = fromBits(0x7149f2caU);
    channel.disableDecision = configuration.disableDecision;
    channel.extraAnalysisBank = configuration.extraAnalysisBank;
    channel.shapeControl = 1;
    if (configuration.rawArgument4 > 32000U)
        channel.shapeControl = configuration.processingMode == 0x60 ? 4U : 0U;
}

void initializeDecision(AnalysisInputDecisionState& state) noexcept
{
    // Original 417B50 writes only these members; reserved storage is not read.
    for (std::uint16_t& value : state.groupTriggers)
        value = 0;
    for (std::uint16_t& value : state.groupAttributes)
        value = 0;
    state.carriedMarkers = 0;
    state.previousSequence = 0;
    state.previousTrigger = 0;
    state.word3c = 5;
    state.byte40 = 0;
    state.carryLastGroup = 0;
    state.word68 = 8;
    for (std::int32_t& value : state.words6c)
        value = -1;
    state.word88 = 1;
}

void readRing(const AnalysisInputRing& ring, float* destination,
              std::uint32_t count, std::uint32_t readOffset) noexcept
{
    // Original 417A40: the DWORD subtraction/addition precedes unsigned DIV.
    const std::uint32_t numerator = ring.position - readOffset + ring.capacity;
    const std::uint32_t position = numerator % ring.capacity;
    std::uint32_t end = position + count;
    if (ring.capacity <= end)
        end = ring.capacity;
    const std::uint32_t first = end - position;
    std::memmove(destination, ring.samples + position,
                 static_cast<std::size_t>(first) * sizeof(float));
    const std::uint32_t remaining = count - first;
    if (remaining != 0) {
        std::memmove(destination + first, ring.samples + end % ring.capacity,
                     static_cast<std::size_t>(remaining) * sizeof(float));
    }
}

void appendRing(AnalysisInputRing& ring, const float* source,
                std::uint32_t count) noexcept
{
    // Original 4178E0 updates the position after each of its two memmoves.
    const std::uint32_t position = ring.position;
    std::uint32_t end = position + count;
    if (ring.capacity <= end)
        end = ring.capacity;
    const std::uint32_t first = end - position;
    std::memmove(ring.samples + position, source,
                 static_cast<std::size_t>(first) * sizeof(float));
    ring.position = (ring.position + first) % ring.capacity;
    const std::uint32_t remaining = count - first;
    if (remaining != 0) {
        std::memmove(ring.samples + ring.position, source + first,
                     static_cast<std::size_t>(remaining) * sizeof(float));
        ring.position = (ring.position + remaining) % ring.capacity;
    }
}

// Original 40A440 C four-state FIR. A complete input quartet is borrowed
// before its output stores, including the in-place secondary analysis call.
void filterFourTapPacked(const float* source, float* destination, std::uint32_t count,
                         float* delay, const float* coefficients) noexcept
{
#if FLT_EVAL_METHOD == 0
    // Keep the native binary32 rounding points without forcing memory traffic.
    const auto add = [](float first, float second) noexcept { return first + second; };
    const auto multiply = [](float first, float second) noexcept { return first * second; };
#endif
    if (count == 0)
        return;
    float carry[4];
    std::memcpy(carry, delay, sizeof(carry));
    float previousLast = 0.0f;
    float previousSecond = 0.0f;
    float previousThird = 0.0f;
    for (std::uint32_t index = 0; index < count; index += 4) {
        float input[4];
        std::memcpy(input, source + index, sizeof(input));
        const float first = add(carry[0], multiply(input[0], coefficients[0]));
        const float second = add(carry[1], multiply(previousLast, coefficients[0]));
        const float third = add(carry[2], multiply(previousSecond, coefficients[0]));
        const float fourth = add(carry[3], multiply(previousThird, coefficients[0]));
        destination[index] = add(add(add(fourth,
            multiply(previousSecond, coefficients[1])),
            multiply(previousLast, coefficients[2])), multiply(input[0], coefficients[3]));
        destination[index + 1] = add(add(add(third,
            multiply(previousLast, coefficients[1])),
            multiply(input[0], coefficients[2])), multiply(input[1], coefficients[3]));
        destination[index + 2] = add(add(add(second,
            multiply(input[0], coefficients[1])),
            multiply(input[1], coefficients[2])), multiply(input[2], coefficients[3]));
        destination[index + 3] = add(add(add(first,
            multiply(input[1], coefficients[1])),
            multiply(input[2], coefficients[2])), multiply(input[3], coefficients[3]));
        for (float& value : carry)
            value = 0.0f;
        previousLast = input[3];
        previousSecond = input[2];
        previousThird = input[1];
    }
    const float c3zero = multiply(0.0f, coefficients[3]);
    const float c2zero = multiply(0.0f, coefficients[2]);
    const float c1zero = multiply(0.0f, coefficients[1]);
    const float c0zero = multiply(0.0f, coefficients[0]);
    delay[0] = add(c3zero, add(add(c0zero, c1zero), c2zero));
    delay[1] = add(c3zero, add(add(multiply(previousLast, coefficients[0]), c1zero), c2zero));
    delay[2] = add(c3zero, add(add(multiply(previousSecond, coefficients[0]),
                                  multiply(previousLast, coefficients[1])), c2zero));
    delay[3] = add(c3zero, add(add(multiply(previousThird, coefficients[0]),
                                  multiply(previousSecond, coefficients[1])),
                              multiply(previousLast, coefficients[2])));
}

void filterFourTap(const float* source, float* destination, std::uint32_t count,
                   float* delay, const float* coefficients,
                   std::int32_t cpuSelector) noexcept
{
    if (cpuSelector > 0) {
        filterFourTapPacked(source, destination, count, delay, coefficients);
        return;
    }
    // Actual 40A190, selected by the nonpositive 40A640 dispatch.
    // Owned rings split only at multiples of 64; every positive count is >=4.
    if (count == 0)
        return;
    destination[0] = add(multiply(source[0], coefficients[3]), delay[0]);
    destination[1] = add(add(multiply(source[0], coefficients[2]), delay[1]),
                         multiply(source[1], coefficients[3]));
    destination[2] = add(
        add(add(multiply(source[0], coefficients[1]), delay[2]),
            multiply(source[1], coefficients[2])),
        multiply(coefficients[3], source[2]));
    destination[3] = add(
        add(add(multiply(source[0], coefficients[0]),
                multiply(source[1], coefficients[1])),
            multiply(source[2], coefficients[2])),
        multiply(source[3], coefficients[3]));
    for (std::uint32_t index = 4; index < count; index += 4) {
        // Each output precedes source reloads for the next output. In the
        // secondary in-place call these reloads observe the preceding writes.
        const float* input = source + index - 4;
        destination[index] = add(
            add(add(multiply(input[1], coefficients[0]),
                    multiply(coefficients[1], input[2])),
                multiply(input[3], coefficients[2])),
            multiply(input[4], coefficients[3]));
        destination[index + 1] = add(
            add(add(multiply(coefficients[0], input[2]),
                    multiply(coefficients[1], input[3])),
                multiply(input[4], coefficients[2])),
            multiply(input[5], coefficients[3]));
        destination[index + 2] = add(
            add(add(multiply(input[3], coefficients[0]),
                    multiply(input[4], coefficients[1])),
                multiply(input[5], coefficients[2])),
            multiply(coefficients[3], input[6]));
        destination[index + 3] = add(
            add(add(multiply(input[4], coefficients[0]),
                    multiply(input[5], coefficients[1])),
                multiply(input[6], coefficients[2])),
            multiply(input[7], coefficients[3]));
    }
    const float* tail = source + count - 4;
    delay[0] = add(add(multiply(tail[1], coefficients[0]),
                       multiply(coefficients[1], tail[2])),
                   multiply(tail[3], coefficients[2]));
    delay[1] = add(multiply(coefficients[0], tail[2]),
                   multiply(coefficients[1], tail[3]));
    delay[2] = multiply(tail[3], coefficients[0]);
}

float peak32(const float* source) noexcept
{
    // Original 412940 converts float->double, clears the double sign, then
    // converts back. For finite floats this is exactly the raw sign-bit clear.
    float peak = maximum(absolute(source[0]), fromBits(0xff7fffffU));
    for (std::size_t index = 1; index < 32; ++index)
        peak = maximum(absolute(source[index]), peak);
    return peak;
}

void setInstantaneousPeaks(AnalysisInputChannel& channel, float filteredPeak,
                           float pcmPeak, bool usePcm) noexcept
{
    channel.peaks[2].current = filteredPeak;
    if (usePcm)
        channel.pcmPeaks[2].current = pcmPeak;
    channel.flagPeaks[2].current = filteredPeak;
    channel.peaks[1].current =
        maximum(channel.peaks[2].current, channel.peaks[2].history[3]);
    channel.flagPeaks[1].current =
        maximum(channel.flagPeaks[2].current, channel.flagPeaks[2].history[3]);
    if (usePcm)
        channel.pcmPeaks[1].current =
            maximum(channel.pcmPeaks[2].current, channel.pcmPeaks[2].history[3]);
    channel.peaks[0].current =
        maximum(channel.peaks[1].current, channel.peaks[1].history[2]);
    channel.flagPeaks[0].current =
        maximum(channel.flagPeaks[1].current, channel.flagPeaks[1].history[2]);
    if (usePcm)
        channel.pcmPeaks[0].current =
            maximum(channel.pcmPeaks[1].current, channel.pcmPeaks[1].history[2]);
}

void primaryRise(std::uint16_t& flags, float previous, float current,
                 float ratio, double limit) noexcept
{
    const float scaled = multiply(ratio, current);
    if (previous < scaled)
        flags = static_cast<double>(current) <= limit ? 1U : 2U;
}

void attributeRise(std::uint16_t& flags, float previous, float current,
                   float ratio, double limit, bool replace) noexcept
{
    const float scaled = multiply(ratio, current);
    if (!(previous < scaled))
        return;
    if (static_cast<double>(current) <= limit) {
        if (replace)
            flags = static_cast<std::uint16_t>(flags & 0xffefU);
        flags = static_cast<std::uint16_t>(flags | 8U);
    } else {
        if (replace)
            flags = static_cast<std::uint16_t>(flags & 0xfff7U);
        flags = static_cast<std::uint16_t>(flags | 0x10U);
    }
}

void shiftPeak(AnalysisInputPeakTrack& track, float decay, bool blend) noexcept
{
    const float previous = track.history[3];
    track.history[0] = track.history[1];
    track.history[1] = track.history[2];
    track.history[2] = previous;
    if (blend && previous > track.current) {
        const float weightedPrevious = multiply(previous, decay);
        track.history[3] = weightedPrevious;
        track.history[3] = add(multiply(subtract(fromBits(0x3f800000U), decay),
                                         track.current),
                                weightedPrevious);
    } else {
        track.history[3] = track.current;
    }
}

void advancePeaks(AnalysisInputChannel& channel,
                  const AnalysisInputConfiguration& configuration) noexcept
{
    // 412940's source loop advances by three, with its three track updates
    // explicitly unrolled. Only the last of these tracks reaches decay.
    for (std::size_t index = 0; index < 3; ++index) {
        shiftPeak(channel.peaks[index], configuration.peakDecays[index], index == 2);
        if ((configuration.flags & 1U) != 0U)
            shiftPeak(channel.flagPeaks[index], configuration.flagDecays[index],
                      index == 2);
    }
}

void primaryFeatures(AnalysisInputChannel& channel, const float* filtered,
                     const float* pcm,
                     const AnalysisInputConfiguration& configuration,
                     std::int32_t processingMode) noexcept
{
    const float primaryRatios[3] = {configuration.peakRatios[0],
                                    configuration.peakRatios[1],
                                    configuration.peakRatios[2]};
    const float alternateRatios[3] = {configuration.flagRatios[0],
                                      configuration.flagRatios[1],
                                      configuration.flagRatios[2]};
    const float pcmRatio = configuration.peakRatios[3];
    const double comparisonLimit = doubleFromBits(0x40747ae147ae147bULL);
    const float clearLimit = fromBits(0x428c0000U);
    const float pcmLimit = fromBits(0x447a0000U);
    const bool usePcm = processingMode > 0x20;
    for (std::uint32_t segment = 0; segment < 32; ++segment) {
        const float filteredPeak = peak32(filtered + segment * 32);
        const float pcmPeak = usePcm ? peak32(pcm + segment * 32) : filteredPeak;
        setInstantaneousPeaks(channel, filteredPeak, pcmPeak, usePcm);
        const std::uint32_t ordinal = segment + 1;
        std::uint16_t flags = 0;
        if ((ordinal & 3U) == 0U) {
            primaryRise(flags, channel.peaks[0].history[0],
                        channel.peaks[0].current, primaryRatios[0], comparisonLimit);
            if ((configuration.flags & 1U) != 0U)
                attributeRise(flags, channel.flagPeaks[0].history[0],
                              channel.flagPeaks[0].current, alternateRatios[0],
                              comparisonLimit, false);
        }
        if ((ordinal & 1U) == 0U) {
            primaryRise(flags, channel.peaks[1].history[2],
                        channel.peaks[1].current, primaryRatios[1], comparisonLimit);
            if ((configuration.flags & 1U) != 0U)
                attributeRise(flags, channel.flagPeaks[1].history[2],
                              channel.flagPeaks[1].current, alternateRatios[1],
                              comparisonLimit, true);
        }
        primaryRise(flags, channel.peaks[2].history[3], channel.peaks[2].current,
                    primaryRatios[2], comparisonLimit);
        if ((configuration.flags & 1U) != 0U)
            attributeRise(flags, channel.flagPeaks[2].history[3],
                          channel.flagPeaks[2].current, alternateRatios[2],
                          comparisonLimit, true);
        channel.segmentFlags[segment] = flags;
        if ((ordinal & 3U) == 0U && channel.peaks[0].current < clearLimit)
            std::memset(channel.segmentFlags + segment - 3, 0, 4 * sizeof(std::uint16_t));

        if (usePcm && (ordinal & 3U) == 0U) {
            float priorMinimum = channel.pcmHistory[0];
            for (std::size_t index = 1; index < 4; ++index) {
                if (channel.pcmHistory[index] <= priorMinimum)
                    priorMinimum = channel.pcmHistory[index];
            }
            const float peak = channel.pcmPeaks[0].current;
            const float scaled = multiply(primaryRatios[0], peak);
            if ((channel.pcmPeaks[0].history[0] < scaled ||
                 priorMinimum < multiply(peak, pcmRatio)) &&
                pcmLimit < peak)
                channel.segmentFlags[segment] = static_cast<std::uint16_t>(
                    channel.segmentFlags[segment] | 4U);
        }

        // Feature comparisons consume the old histories; shifting follows them.
        advancePeaks(channel, configuration);
        if (usePcm) {
            for (AnalysisInputPeakTrack& track : channel.pcmPeaks) {
                track.history[0] = track.history[1];
                track.history[1] = track.history[2];
                track.history[2] = track.history[3];
                track.history[3] = track.current;
            }
            if ((ordinal & 3U) == 0U) {
                channel.pcmHistory[0] = channel.pcmHistory[1];
                channel.pcmHistory[1] = channel.pcmHistory[2];
                channel.pcmHistory[2] = channel.pcmHistory[3];
                channel.pcmHistory[3] = channel.pcmPeaks[2].current;
            }
        }
    }
}

float sum64(const float* values) noexcept
{
    // 002360 -> 1E1E0, hint 1: the reached scratch input is 16-byte aligned
    // and has exactly 64 entries. Preserve all 32 accumulators and their fold.
    const auto sumAdd = [](float first, float second) noexcept {
#if FLT_EVAL_METHOD == 0
        return first + second;
#else
        return add(first, second);
#endif
    };
    float lanes[32]{};
    for (std::size_t index = 0; index < 32; ++index)
        lanes[index] = sumAdd(lanes[index], values[index]);
    for (std::size_t index = 0; index < 32; ++index)
        lanes[index] = sumAdd(lanes[index], values[index + 32]);
    const std::size_t foldOrder[32] = {
        0, 4, 8, 12, 16, 20, 24, 28, 2, 6, 10, 14, 18, 22, 26, 30,
        1, 5, 9, 13, 17, 21, 25, 29, 3, 7, 11, 15, 19, 23, 27, 31};
    float sum = lanes[foldOrder[0]];
    for (std::size_t index = 1; index < 32; ++index)
        sum = sumAdd(sum, lanes[foldOrder[index]]);
    return static_cast<float>(0.0 + static_cast<double>(sum));
}

float minimumHistory8(const float* values) noexcept
{
    // 0024C0 -> 22C70, reached aligned eight-float domain. Each packed
    // minimum keeps its second operand, then lanes 0/2 and 1/3 are reduced.
    float lanes[4];
    for (std::size_t index = 0; index < 4; ++index) {
        lanes[index] = minimum(values[index], values[0]);
        lanes[index] = minimum(values[index + 4], lanes[index]);
    }
    const float first = minimum(lanes[0], lanes[2]);
    const float second = minimum(lanes[1], lanes[3]);
    return second <= first ? second : first;
}

void secondaryFeatures(AnalysisInputChannel& channel, const float* filtered,
                       const AnalysisInputConfiguration& configuration) noexcept
{
    alignas(16) float absoluteSamples[64];
    const float decay = configuration.envelopeDecay;
    const float ratio = configuration.envelopeRatio;
    const float bias = fromBits(0x461c4000U);
    for (std::size_t block = 0; block < 16; ++block) {
        // 0023C0 -> 1EEB0 clears the sign bit; it does not square samples.
        for (std::size_t index = 0; index < 64; ++index)
            absoluteSamples[index] = absolute(filtered[block * 64 + index]);
        float measured = add(0.0f, sum64(absoluteSamples));
        measured = add(measured, bias);
        if (measured > channel.envelope) {
            channel.envelopeHold = 0;
            channel.envelope = measured;
        } else if (channel.envelopeHold > 0) {
            channel.envelope = multiply(channel.envelope, decay);
        } else {
            ++channel.envelopeHold;
        }
        ++channel.envelopeHistoryIndex;
        if (channel.envelopeHistoryIndex > 7)
            channel.envelopeHistoryIndex = 0;
        channel.envelopeHistory[channel.envelopeHistoryIndex] = channel.envelope;
        const float priorMinimum = minimumHistory8(channel.envelopeHistory);
        const float envelope = channel.envelope;
        if (priorMinimum < multiply(envelope, ratio) && 0.0f < envelope) {
            // The native event replaces this USHORT rather than ORing it.
            channel.segmentFlags[block * 2] = 0x20;
            // 0024A0 -> 22AB0 -> 1F900 repeats the envelope's raw DWORD.
            for (float& value : channel.envelopeHistory)
                value = envelope;
        }
    }
}

void decideSequence(AnalysisInputDecisionState& state,
                    const std::uint16_t* segmentFlags, std::uint32_t& sequence,
                    std::uint16_t& outputMarkers) noexcept
{
    outputMarkers = state.carriedMarkers;
    state.carriedMarkers = 0;
    for (std::size_t index = 4; index < 12; ++index) {
        state.groupTriggers[index] = 0;
        state.groupAttributes[index] = 0;
    }
    for (std::size_t group = 0; group < 8; ++group) {
        for (std::size_t part = 0; part < 4; ++part) {
            const std::uint16_t flags = segmentFlags[group * 4 + part];
            std::uint16_t& attributes = state.groupAttributes[group + 4];
            if ((flags & 0x18U) != 0U)
                attributes = static_cast<std::uint16_t>(attributes | 0x20U);
            if ((flags & 4U) != 0U)
                attributes = static_cast<std::uint16_t>(attributes | 0x10U);
            if ((flags & 3U) != 0U || (flags & 0x20U) != 0U)
                state.groupTriggers[group + 4] = 1;
        }
    }
    if (state.carryLastGroup != 0)
        state.groupTriggers[0] = 1;
    state.carryLastGroup = state.groupTriggers[7] == 1 ? 1U : 0U;
    bool trigger = false;
    for (std::size_t group = 0; group < 8; ++group) {
        if (state.groupTriggers[group] == 1 ||
            (state.groupTriggers[group] == 8 && state.previousTrigger != 0))
            trigger = true;
        if ((state.groupAttributes[group] & 0x10U) != 0U)
            state.carriedMarkers = static_cast<std::uint16_t>(state.carriedMarkers | 1U);
        if ((state.groupAttributes[group] & 0x20U) != 0U)
            state.carriedMarkers = static_cast<std::uint16_t>(state.carriedMarkers | 2U);
    }
    if ((segmentFlags[16] & 0x22U) != 0U || (segmentFlags[17] & 0x22U) != 0U)
        trigger = true;
    for (std::size_t index = 0; index < 4; ++index) {
        state.groupTriggers[index] = state.groupTriggers[index + 8];
        state.groupAttributes[index] = state.groupAttributes[index + 8];
    }

    if (!trigger && state.previousTrigger == 0) {
        switch (state.previousSequence) {
        case 0:
        case 3:
            sequence = 0;
            state.previousTrigger = 0;
            return;
        case 1:
        case 2:
            sequence = 3;
            state.previousTrigger = 0;
            return;
        default:
            break;
        }
    } else {
        switch (state.previousSequence) {
        case 0:
        case 3:
            sequence = 1;
            state.previousTrigger = trigger ? 1U : 0U;
            return;
        case 1:
        case 2:
            sequence = 2;
            outputMarkers = 0;
            state.previousTrigger = trigger ? 1U : 0U;
            return;
        default:
            break;
        }
    }
    if (sequence == 2)
        outputMarkers = 0;
    state.previousTrigger = trigger ? 1U : 0U;
}

}  // namespace

std::int32_t CreateOwnedAnalysisInputChannel(
    OwnedAnalysisInputChannel** out,
    const AnalysisInputChannelConfiguration& configuration) noexcept
{
    if (out == nullptr)
        return -8;
    if ((configuration.processingMode != 0x20 && configuration.processingMode != 0x40 &&
         configuration.processingMode != 0x60) ||
        !validPowerModulo(configuration.powerAlignment.longModulo32) ||
        !validPowerModulo(configuration.powerAlignment.shortModulo32))
        return -6;
    OwnedAnalysisInputChannel* owner = new (std::nothrow) OwnedAnalysisInputChannel;
    if (owner == nullptr)
        return -9;
    owner->channel = allocate<AnalysisInputChannel>(sizeof(AnalysisInputChannel));
    if (owner->channel == nullptr) {
        destroy(owner);
        return -9;
    }
    initializePrefix(*owner->channel, configuration);
    owner->ring = allocate<AnalysisInputRing>(sizeof(AnalysisInputRing), true);
    owner->ringSamples = allocate<float>(kAnalysisInputRingSamples * sizeof(float), true);
    owner->samples = allocate<float>(kFrameBytes);
    if (configuration.disableDecision == 0) {
        owner->decision = allocate<AnalysisInputDecisionState>(sizeof(AnalysisInputDecisionState));
        if (owner->decision != nullptr)
            initializeDecision(*owner->decision);
    }
    owner->transformed = allocate<float>(kFrameBytes, true);
    const bool dual = configuration.processingMode > 0x40;
    owner->alternateTransformed = dual ? allocate<float>(kFrameBytes, true)
                                       : owner->transformed;
    const std::size_t storageBytes = (dual ? 2U : 1U) * kFrameBytes + 8U;
    owner->segmentInputStorage = allocate<float>(storageBytes, true);
    // 3F9DC0 requests 16-byte alignment; the native sum observes actual alignment.
    owner->plane1e0 = allocatePowerPlane(configuration.powerAlignment.longModulo32,
                                         &owner->plane1e0Allocation);
    owner->plane228 = allocatePowerPlane(configuration.powerAlignment.shortModulo32,
                                         &owner->plane228Allocation);
    if (owner->ring == nullptr || owner->ringSamples == nullptr || owner->samples == nullptr ||
        (configuration.disableDecision == 0 && owner->decision == nullptr) ||
        owner->transformed == nullptr || owner->alternateTransformed == nullptr ||
        owner->segmentInputStorage == nullptr || owner->plane1e0 == nullptr ||
        owner->plane228 == nullptr) {
        destroy(owner);
        return -9;
    }
    // 417980 zeroes the ring and 417AE0 fills its complete capacity, leaving
    // position zero. No cursor advance or synthetic input frame is added here.
    owner->ring->capacity = kAnalysisInputRingSamples;
    owner->ring->samples = owner->ringSamples;
    AnalysisInputChannel& channel = *owner->channel;
    channel.ring = owner->ring;
    channel.samples = owner->samples;
    channel.decision = owner->decision;
    channel.transformed = owner->transformed;
    channel.alternateTransformed = owner->alternateTransformed;
    channel.segmentInputStorage = owner->segmentInputStorage;
    channel.plane1e0 = owner->plane1e0;
    channel.plane228 = owner->plane228;
    for (std::size_t segment = 0; segment < 8; ++segment) {
        const std::size_t offset = segment * kAnalysisInputSegmentSamples;
        channel.segmentInputs[segment][0] = owner->segmentInputStorage + offset;
        channel.segmentInputs[segment][1] = owner->segmentInputStorage + offset +
                                            (dual ? kAnalysisInputSamples : 0U);
        channel.segmentPlanes[segment] = owner->plane228 + offset;
    }
    *out = owner;
    return 0;
}

AnalysisInputChannel* GetOwnedAnalysisInputChannel(OwnedAnalysisInputChannel* owner) noexcept
{
    return owner == nullptr ? nullptr : owner->channel;
}

const AnalysisInputChannel* GetOwnedAnalysisInputChannel(
    const OwnedAnalysisInputChannel* owner) noexcept
{
    return owner == nullptr ? nullptr : owner->channel;
}

void DestroyOwnedAnalysisInputChannel(OwnedAnalysisInputChannel* owner) noexcept
{
    destroy(owner);
}

std::uint64_t ProcessAnalysisInputFrames(
    AnalysisInputChannel* const* channels, std::int32_t channelCount,
    std::uint64_t sampleCount, const float* planarPcm,
    std::uint8_t enableDecision, const AnalysisInputConfiguration* configuration,
    std::int32_t processingMode, const AnalysisInputPair* const* pairs,
    std::int32_t pairCount, std::uint32_t* sequences,
    const std::uint8_t* channelFlags, std::int32_t cpuSelector) noexcept
{
    if (channelCount < 0 || channelCount > 8 ||
        static_cast<std::uint32_t>(sampleCount) != kAnalysisInputSamples)
        return 0xfffffffaULL;
    alignas(16) float filtered[kAnalysisInputSamples];
    const float* frame = planarPcm;
    for (std::int32_t channelIndex = 0; channelIndex < channelCount; ++channelIndex) {
        AnalysisInputChannel& channel = *channels[channelIndex];
        readRing(*channel.ring, channel.samples, kAnalysisInputSamples, kReadOffset);
        const std::uint32_t oldPosition = channel.ring->position;
        appendRing(*channel.ring, frame, kAnalysisInputSamples);
        if (channel.disableDecision == 0 && enableDecision == 1) {
            AnalysisInputRing& ring = *channel.ring;
            std::uint32_t end = oldPosition + kAnalysisInputSamples;
            if (ring.capacity <= end)
                end = ring.capacity;
            const std::uint32_t first = end - oldPosition;
            filterFourTap(ring.samples + oldPosition, filtered, first,
                          channel.primaryDelay, channel.primaryCoefficients, cpuSelector);
            const std::uint32_t remaining = kAnalysisInputSamples - first;
            if (remaining != 0)
                filterFourTap(ring.samples + end % ring.capacity, filtered + first,
                              remaining, channel.primaryDelay,
                              channel.primaryCoefficients, cpuSelector);
            primaryFeatures(channel, filtered, frame, *configuration, processingMode);
            if ((configuration->flags & 2U) != 0U) {
                filterFourTap(filtered, filtered, kAnalysisInputSamples,
                              channel.secondaryDelay, channel.secondaryCoefficients, cpuSelector);
                secondaryFeatures(channel, filtered, *configuration);
            }
            decideSequence(*channel.decision, channel.segmentFlags,
                           sequences[channelIndex], channel.currentMarkers);
        } else {
            sequences[channelIndex] = 0;
        }
        frame += kAnalysisInputSamples;
    }
    for (std::int32_t pairIndex = 0; pairIndex < pairCount; ++pairIndex) {
        const std::int32_t first = pairs[pairIndex]->firstChannel;
        const std::int32_t second = pairs[pairIndex]->secondChannel;
        std::uint32_t firstSequence = sequences[first];
        if (firstSequence == 0) {
            firstSequence = sequences[second];
            sequences[first] = firstSequence;
        }
        std::uint32_t secondSequence = sequences[second];
        if (secondSequence == 0) {
            sequences[second] = firstSequence;
            secondSequence = firstSequence;
        }
        firstSequence = sequences[first];
        if (firstSequence == 2 || secondSequence == 2) {
            sequences[first] = 2;
            sequences[second] = 2;
            secondSequence = 2;
            firstSequence = sequences[first];
        }
        if ((firstSequence == 1 && secondSequence == 3) ||
            (firstSequence == 3 && secondSequence == 1)) {
            sequences[first] = 2;
            sequences[second] = 2;
        }
    }
    for (std::int32_t index = 0; index < channelCount; ++index) {
        if (channelFlags[index] == 0)
            channels[index]->decision->previousSequence = sequences[index];
    }
    return 0;
}

std::uint64_t ProcessAnalysisInputFramesSelectorZero(
    AnalysisInputChannel* const* channels, std::int32_t channelCount,
    std::uint64_t sampleCount, const float* planarPcm,
    std::uint8_t enableDecision, const AnalysisInputConfiguration* configuration,
    std::int32_t processingMode, const AnalysisInputPair* const* pairs,
    std::int32_t pairCount, std::uint32_t* sequences,
    const std::uint8_t* channelFlags) noexcept
{
    return ProcessAnalysisInputFrames(channels, channelCount, sampleCount,
        planarPcm, enableDecision, configuration, processingMode, pairs,
        pairCount, sequences, channelFlags, 0);
}

}  // namespace catb::aac::recovered
