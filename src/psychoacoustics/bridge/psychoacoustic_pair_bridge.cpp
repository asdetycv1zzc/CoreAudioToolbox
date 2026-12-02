#include "psychoacoustic_pair_bridge.h"

#include "analysis_source_planes.h"
#include "backend_six_runtime.h"
#include "pam_arithmetic.h"
#include "pam_indexed_scaling.h"
#include "pam_scalar_math.h"
#include "pam_work_preparation.h"
#include "psychoacoustic_model.h"
#include "psychoacoustic_pam_bridge.h"
#include "scalar_logarithm.h"
#include "detail/portable_numeric.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
// #include <emmintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(void*) == 8);
static_assert(sizeof(float) == 4);

constexpr char kSourceFile[] =
    "d:\\bwa\\c21549c5-e2f3-0\\coreaudiowin-50.3\\srcroot\\source\\audiocodecs\\source\\audiocodecs\\codecs\\mpeg4\\aacencoder\\psymain.c";

// Actual ushort arrays referenced by 7F8A70's 16-byte records. The native
// record zero contains the invalid pointer FFFFFFFF and is outside this domain.
constexpr std::uint16_t kGroupMasks1[] = {0x00};
constexpr std::uint16_t kGroupMasks2[] = {0x01, 0x02, 0x04, 0x08, 0x10, 0x20, 0x40};
constexpr std::uint16_t kGroupMasks3[] = {
    0x03, 0x05, 0x06, 0x09, 0x0a, 0x0c, 0x11, 0x12, 0x14, 0x18, 0x21,
    0x22, 0x24, 0x28, 0x30, 0x41, 0x42, 0x44, 0x48, 0x50, 0x60};
constexpr std::uint16_t kGroupMasks4[] = {
    0x07, 0x0b, 0x0d, 0x0e, 0x13, 0x15, 0x16, 0x19, 0x1a, 0x1c, 0x23,
    0x25, 0x26, 0x29, 0x2a, 0x2c, 0x31, 0x32, 0x34, 0x38, 0x43, 0x45,
    0x46, 0x49, 0x4a, 0x4c, 0x51, 0x52, 0x54, 0x58, 0x61, 0x62, 0x64,
    0x68, 0x70};
constexpr std::uint16_t kGroupMasks5[] = {
    0x0f, 0x17, 0x1b, 0x1d, 0x1e, 0x27, 0x2b, 0x2d, 0x2e, 0x33, 0x35,
    0x36, 0x39, 0x3a, 0x3c, 0x47, 0x4b, 0x4d, 0x4e, 0x53, 0x55, 0x56,
    0x59, 0x5a, 0x5c, 0x63, 0x65, 0x66, 0x69, 0x6a, 0x6c, 0x71, 0x72,
    0x74, 0x78};
constexpr std::uint16_t kGroupMasks6[] = {
    0x1f, 0x2f, 0x37, 0x3b, 0x3d, 0x3e, 0x4f, 0x57, 0x5b, 0x5d, 0x5e,
    0x67, 0x6b, 0x6d, 0x6e, 0x73, 0x75, 0x76, 0x79, 0x7a, 0x7c};
constexpr std::uint16_t kGroupMasks7[] = {0x3f, 0x5f, 0x6f, 0x77, 0x7b, 0x7d, 0x7e};
constexpr std::uint16_t kGroupMasks8[] = {0x7f};

struct GroupCandidates {
    const std::uint16_t* masks;
    std::uint16_t count;
};

constexpr GroupCandidates kGroupCandidates[] = {
    {nullptr, 0}, {kGroupMasks1, 1}, {kGroupMasks2, 7}, {kGroupMasks3, 21},
    {kGroupMasks4, 35}, {kGroupMasks5, 35}, {kGroupMasks6, 21},
    {kGroupMasks7, 7}, {kGroupMasks8, 1}};

template <typename T>
T read(const void* base, std::int64_t offset) noexcept
{
    T value;
    std::memcpy(&value, static_cast<const unsigned char*>(base) + offset,
                sizeof(value));
    return value;
}

template <typename T>
void write(void* base, std::int64_t offset, T value) noexcept
{
    std::memcpy(static_cast<unsigned char*>(base) + offset, &value, sizeof(value));
}

void* at(void* base, std::int64_t offset) noexcept
{
    return static_cast<unsigned char*>(base) + offset;
}

const void* at(const void* base, std::int64_t offset) noexcept
{
    return static_cast<const unsigned char*>(base) + offset;
}

float* floats(void* base, std::int64_t offset) noexcept
{
    return static_cast<float*>(at(base, offset));
}

const float* floats(const void* base, std::int64_t offset) noexcept
{
    return static_cast<const float*>(at(base, offset));
}

float fromBits(std::uint32_t bits) noexcept
{
    float value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

std::int32_t signedBits(std::uint32_t bits) noexcept
{
    std::int32_t value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

std::int32_t add32(std::int32_t first, std::int32_t second) noexcept
{
    return signedBits(static_cast<std::uint32_t>(first) +
                      static_cast<std::uint32_t>(second));
}

std::int32_t sub32(std::int32_t first, std::int32_t second) noexcept
{
    return signedBits(static_cast<std::uint32_t>(first) -
                      static_cast<std::uint32_t>(second));
}

#if 0  // Retained original SSE scalar wrappers and packed blocks.
float add(float first, float second) noexcept
{ return _mm_cvtss_f32(_mm_add_ss(_mm_set_ss(first), _mm_set_ss(second))); }
float subtract(float first, float second) noexcept
{ return _mm_cvtss_f32(_mm_sub_ss(_mm_set_ss(first), _mm_set_ss(second))); }
float multiply(float first, float second) noexcept
{ return _mm_cvtss_f32(_mm_mul_ss(_mm_set_ss(first), _mm_set_ss(second))); }
float divide(float first, float second) noexcept
{ return _mm_cvtss_f32(_mm_div_ss(_mm_set_ss(first), _mm_set_ss(second))); }
float fromInt(std::int32_t value) noexcept
{ return _mm_cvtss_f32(_mm_cvtsi32_ss(_mm_setzero_ps(), value)); }
enum class BinaryOperation { reverseSubtract, reverseDivide, minimum, maximum };
// Retained original four-float packed operation and access order.
void binaryPackedSse(const float* first, const float* second,
                     float* destination, std::int32_t count,
                     BinaryOperation operation) noexcept
{
    for (std::int32_t index = 0; index < count; index += 4) {
        const __m128 firstValues = _mm_loadu_ps(first + index);
        const __m128 secondValues = _mm_loadu_ps(second + index);
        __m128 result;
        if (operation == BinaryOperation::reverseSubtract)
            result = _mm_sub_ps(secondValues, firstValues);
        else if (operation == BinaryOperation::minimum)
            result = _mm_min_ps(firstValues, secondValues);
        else
            result = _mm_max_ps(firstValues, secondValues);
        _mm_storeu_ps(destination + index, result);
    }
}
void absolutePackedSse(const float* source, float* destination,
                       std::int32_t count) noexcept
{
    const __m128 mask = _mm_castsi128_ps(_mm_set1_epi32(0x7fffffff));
    for (std::int32_t index = 0; index < count; index += 4)
        _mm_storeu_ps(destination + index,
            _mm_and_ps(_mm_loadu_ps(source + index), mask));
}
#endif

float add(float first, float second) noexcept
{
    return detail::AddFloat32(first, second);
}
float subtract(float first, float second) noexcept
{
    return detail::SubtractFloat32(first, second);
}
float multiply(float first, float second) noexcept
{
    return detail::MultiplyFloat32(first, second);
}
float divide(float first, float second) noexcept
{
    return detail::DivideFloat32(first, second);
}

float fromInt(std::int32_t value) noexcept
{
    return static_cast<float>(value);
}

enum class BinaryOperation { reverseSubtract, reverseDivide, minimum, maximum };

template <BinaryOperation operation>
float binaryScalar(float first, float second) noexcept
{
    if constexpr (operation == BinaryOperation::reverseSubtract)
        return subtract(second, first);
    else if constexpr (operation == BinaryOperation::reverseDivide)
        return divide(second, first);
    else if constexpr (operation == BinaryOperation::minimum)
        return detail::MinFloat32SecondOnTie(first, second);
    else
        return detail::MaxFloat32SecondOnTie(first, second);
}

// The reached CPU0 bodies have distinct access batches. 002320/01DB80 loads
// eight from both sources before storing; 002340/01E040 divides individually.
// 002380/01E870 and 0023A0/01EB90 select MIN and MAX respectively, with scalar
// overlap paths and four-float access batches for disjoint packed ranges.
template <BinaryOperation operation>
void binaryUnit(const float* first, const float* second, float* destination,
                std::int32_t count) noexcept
{
    std::int32_t index = 0;
    if constexpr (operation == BinaryOperation::reverseDivide) {
        for (; index < count; ++index)
            destination[index] = divide(second[index], first[index]);
        return;
    } else {
        const std::uintptr_t address = reinterpret_cast<std::uintptr_t>(destination);
        bool allowPacked = true;
        if constexpr (operation == BinaryOperation::minimum ||
                      operation == BinaryOperation::maximum) {
            const std::uintptr_t firstAddress = reinterpret_cast<std::uintptr_t>(first);
            const std::uintptr_t secondAddress = reinterpret_cast<std::uintptr_t>(second);
            const std::uintptr_t span = static_cast<std::uintptr_t>(count) * 4;
            const auto overlaps = [address, span](std::uintptr_t source) noexcept {
                return address >= source ? address - source < span : source - address < span;
            };
            allowPacked = !overlaps(firstAddress) && !overlaps(secondAddress);
        }
        if (allowPacked && count >= 8 && (address & 3u) == 0u) {
            const std::int32_t prefix = (address & 15u) == 0u ? 0 :
                static_cast<std::int32_t>((16u - (address & 15u)) >> 2);
            if (prefix + 8 <= count) {
                for (; index < prefix; ++index)
                    destination[index] = binaryScalar<operation>(first[index], second[index]);
                const std::int32_t end = count - ((count - prefix) & 7);
                for (; index < end; index += 8) {
                // Retained SSE access order, implemented as scalar 8-value batches.
                float firstValues[8];
                float secondValues[8];
                float results[8];
                if constexpr (operation == BinaryOperation::reverseSubtract) {
                    for (int lane = 0; lane < 8; ++lane)
                        secondValues[lane] = second[index + lane];
                    for (int lane = 0; lane < 8; ++lane)
                        firstValues[lane] = first[index + lane];
                } else {
                    for (int lane = 0; lane < 8; ++lane)
                        firstValues[lane] = first[index + lane];
                    for (int lane = 0; lane < 8; ++lane)
                        secondValues[lane] = second[index + lane];
                }
                for (int lane = 0; lane < 8; ++lane)
                    results[lane] = binaryScalar<operation>(
                        firstValues[lane], secondValues[lane]);
                for (int lane = 0; lane < 8; ++lane)
                    destination[index + lane] = results[lane];
                }
            }
        }
        for (; index < count; ++index)
            destination[index] = binaryScalar<operation>(first[index], second[index]);
    }
}

// Original CPU0 0023C0 -> 01EEB0, captured 643C80/90 sign masks.
void absoluteUnit(const float* source, float* destination,
                  std::int32_t count) noexcept
{
    std::int32_t index = 0;
    const std::uintptr_t address = reinterpret_cast<std::uintptr_t>(destination);
    if (count >= 8 && (address & 3u) == 0u) {
        const std::int32_t prefix = (address & 15u) == 0u ? 0 :
            static_cast<std::int32_t>((16u - (address & 15u)) >> 2);
        if (prefix + 8 <= count) {
            for (; index < prefix; ++index)
                write(destination, static_cast<std::int64_t>(index) * 4,
                      read<std::uint32_t>(source, static_cast<std::int64_t>(index) * 4) &
                          0x7fffffffu);
            const std::int32_t end = count - ((count - prefix) & 7);
            // Retained SSE aligned batches, now raw scalar DWORD masking.
            for (; index < end; index += 8) {
                std::uint32_t values[8];
                for (int lane = 0; lane < 8; ++lane)
                    values[lane] = read<std::uint32_t>(source,
                        static_cast<std::int64_t>(index + lane) * 4) & 0x7fffffffu;
                for (int lane = 0; lane < 8; ++lane)
                    write(destination, static_cast<std::int64_t>(index + lane) * 4,
                          values[lane]);
            }
        }
    }
    for (; index < count; ++index)
        write(destination, static_cast<std::int64_t>(index) * 4,
              read<std::uint32_t>(source, static_cast<std::int64_t>(index) * 4) &
                  0x7fffffffu);
}

void setBoundaries(std::uint16_t mask, std::int32_t (&boundaries)[9]) noexcept
{
    boundaries[0] = 1;
    for (std::int32_t index = 1; index < 8; ++index)
        boundaries[index] = (mask >> (7 - index)) & 1;
    boundaries[8] = 1;
}

// Original 3FDF80: choose one captured boundary candidate, then publish the
// same run lengths to both decision states. Count arguments are caller locals.
void mergeShortGroups(const float* const* firstRows, const float* const* secondRows,
                      std::int32_t bandCount, std::int32_t& firstCount,
                      std::int32_t* firstRepeats, std::int32_t& secondCount,
                      std::int32_t* secondRepeats) noexcept
{
    float firstLogs[8];
    float secondLogs[8];
    float totalFirst = 0.0f;
    float totalSecond = 0.0f;
    const float bias = fromBits(0x42c80000u);
    for (std::int32_t row = 0; row < 8; ++row) {
        float sum = 0.0f;
        for (std::int32_t band = 2; band < bandCount; ++band)
            sum = add(sum, ComputeScalarLogarithmSse(add(firstRows[row][band], bias), nullptr));
        firstLogs[row] = sum;
        totalFirst = add(totalFirst, sum);
        sum = 0.0f;
        for (std::int32_t band = 2; band < bandCount; ++band)
            sum = add(sum, ComputeScalarLogarithmSse(add(secondRows[row][band], bias), nullptr));
        secondLogs[row] = sum;
        totalSecond = add(totalSecond, sum);
    }

    const std::int32_t sumCounts = add32(firstCount, secondCount);
    std::int32_t count = sumCounts / 2;
    if ((static_cast<std::uint32_t>(sumCounts) & 1u) != 0u) {
        const std::int32_t selected = !(totalSecond > totalFirst) ? firstCount : secondCount;
        count = add32(count, selected & 1);
    }
    const GroupCandidates& candidates = kGroupCandidates[count];
    std::int32_t bestIndex = 0;
    if (count > 1) {
        float bestError = fromBits(0x6753c21cu);
        for (std::int32_t candidate = 0; candidate < candidates.count; ++candidate) {
            std::int32_t boundaries[9];
            setBoundaries(candidates.masks[candidate], boundaries);
            float means[8];
            std::int32_t first = 0;
            do {
                std::int32_t end = first;
                float sum = 0.0f;
                do {
                    sum = add(add(sum, secondLogs[end]), firstLogs[end]);
                    ++end;
                } while (boundaries[end] == 0);
                const float mean = divide(sum, fromInt(end - first));
                for (std::int32_t index = first; index < end; ++index)
                    means[index] = mean;
                first = end;
            } while (first < 8);
            float differences[8];
            for (std::int32_t index = 0; index < 8; ++index)
                differences[index] = subtract(means[index], add(firstLogs[index], secondLogs[index]));
            float error = add(multiply(differences[0], differences[0]), 0.0f);
            for (std::int32_t index = 1; index < 8; ++index)
                error = add(error, multiply(differences[index], differences[index]));
            if (!(bestError <= error)) {
                bestIndex = candidate;
                bestError = error;
            }
        }
    }
    std::int32_t boundaries[9];
    setBoundaries(candidates.masks[bestIndex], boundaries);
    std::int32_t written = 0;
    std::int32_t index = 0;
    do {
        std::int32_t length = 0;
        do {
            ++length;
            ++index;
        } while (boundaries[index] == 0);
        firstRepeats[written] = length;
        secondRepeats[written] = length;
        ++written;
    } while (index < 8);
    firstCount = written;
    secondCount = written;
}

// Native unit-stride FD790 first overwrites destination with the scaled
// comparison plane, then reverse subtraction rereads the overwritten aliases.
void scoreSimilarityRow(const float* first, const float* second,
                        std::int32_t count, float& total, float& selected) noexcept
{
    alignas(16) float comparisonValues[52];
    alignas(16) float differences[52];
    binaryUnit<BinaryOperation::maximum>(first, second, comparisonValues, count);
    float sum;
    (void)SumPsychoacousticFloatRange(
        comparisonValues, static_cast<std::uint32_t>(count), &sum);
    total = add(total, sum);
    binaryUnit<BinaryOperation::reverseSubtract>(first, second, differences, count);
    absoluteUnit(differences, differences, count);
    (void)ScalePamFloatBufferSelectorZero(comparisonValues, fromBits(0x3f333333u), differences, count);
    binaryUnit<BinaryOperation::reverseSubtract>(differences, differences, differences, count);
    for (std::int32_t index = 0; index < count; ++index) {
        if (read<std::int32_t>(differences, static_cast<std::int64_t>(index) * 4) > 0)
            selected = add(selected, comparisonValues[index]);
    }
}

std::uint8_t updatePairGroups(const void* blocks, const void* channels,
                             const void* sequences, const void* pair,
                             const void* configurationSlot,
                             std::int32_t selectionMode) noexcept
{
    const std::int32_t first = read<std::int32_t>(pair, 0);
    const std::int32_t second = read<std::int32_t>(pair, 4);
    const std::int32_t mode = read<std::int32_t>(sequences, static_cast<std::int64_t>(first) * 4);
    const void* const plan = read<const void*>(configurationSlot,
        (mode == 2 ? 0x30 : 0x28) + static_cast<std::int64_t>(first) * 0x30);
    const std::uint16_t count = read<std::uint16_t>(read<const void*>(plan, 0), 2);
    if (mode != read<std::int32_t>(sequences, static_cast<std::int64_t>(second) * 4))
        return 0;

    const void* const firstBlock = read<const void*>(blocks, static_cast<std::int64_t>(first) * 8);
    const void* const secondBlock = read<const void*>(blocks, static_cast<std::int64_t>(second) * 8);
    const float* firstRows[8];
    const float* secondRows[8];
    const std::int32_t rows = mode == 2 ? 8 : 1;
    for (std::int32_t row = 0; row < rows; ++row) {
        firstRows[row] = floats(firstBlock, 0x9cc + row * 0x3c);
        secondRows[row] = floats(secondBlock, 0x9cc + row * 0x3c);
    }
    if (selectionMode < 1) {
        float total = 0.0f;
        float selected = 0.0f;
        for (std::int32_t row = 0; row < rows; ++row)
            scoreSimilarityRow(firstRows[row], secondRows[row], count, total, selected);
        if (!(multiply(total, fromBits(0x3e99999au)) < selected))
            return 0;
    }
    if (mode == 2) {
        void* const firstDecision = read<void*>(read<const void*>(channels,
            static_cast<std::int64_t>(first) * 8), 0x248);
        void* const secondDecision = read<void*>(read<const void*>(channels,
            static_cast<std::int64_t>(second) * 8), 0x248);
        std::int32_t firstCount = read<std::int32_t>(firstDecision, 0x64);
        std::int32_t secondCount = read<std::int32_t>(secondDecision, 0x64);
        mergeShortGroups(firstRows, secondRows, count, firstCount,
            static_cast<std::int32_t*>(at(firstDecision, 0x44)), secondCount,
            static_cast<std::int32_t*>(at(secondDecision, 0x44)));
        write(read<void*>(read<const void*>(channels, static_cast<std::int64_t>(first) * 8), 0x248),
              0x64, firstCount);
        write(read<void*>(read<const void*>(channels, static_cast<std::int64_t>(second) * 8), 0x248),
              0x64, secondCount);
    }
    return 1;
}

// Original search retains record zero as its fallback when no type-1 first
// channel matches either member of the pair.
const void* selectionPayload(const void* toolState, std::int32_t first,
                             std::int32_t second) noexcept
{
    std::uint32_t selected = 0;
    for (std::uint32_t index = 0; index < read<std::uint32_t>(toolState, 4); ++index) {
        const void* const records = read<const void*>(toolState, 0x10);
        const std::int64_t offset = static_cast<std::int64_t>(index) * 0x50;
        if (read<std::int32_t>(records, offset) == 1) {
            const std::int32_t channel = read<std::int32_t>(records, offset + 8);
            if (channel == first || channel == second) {
                selected = index;
                break;
            }
        }
    }
    return read<const void*>(read<const void*>(toolState, 0x10),
                             0x40 + static_cast<std::int64_t>(selected) * 0x50);
}

// Original 3FAD80. Both temporary spectra are transformed completely before
// their powers, band sums and 0.25 factors are published to the pair planes.
void buildPairBandPowers(const float* first0, const float* first1,
                        const float* second0, const float* second1,
                        std::int32_t bandCount, const std::int32_t* boundaries,
                        std::int32_t scaleDivisor, float* sumPowers,
                        float* differencePowers, float* firstScratch,
                        float* secondScratch) noexcept
{
    const std::int32_t shift = scaleDivisor == 8 ? 3 : 0;
    const std::int32_t sampleCount = boundaries[bandCount] >> shift;
    const std::int32_t backend = NativeAnalysisBackendSelector();
    (void)AddPamFloatBuffersNative(second0, first0, firstScratch, sampleCount, backend);
    (void)AddPamFloatBuffersNative(second1, first1, secondScratch, sampleCount, backend);
    (void)SumSquaredPamFloatBuffers(firstScratch, secondScratch,
                                               firstScratch, sampleCount);
    std::int32_t begin = 0;
    for (std::int32_t band = 0; band < bandCount; ++band) {
        const std::int32_t end = boundaries[band + 1] >> shift;
        (void)SumPsychoacousticFloatRange(firstScratch + begin,
            static_cast<std::uint32_t>(sub32(end, begin)), sumPowers + band);
        begin = end;
    }
    (void)ScalePamFloatBufferSelectorZero(sumPowers, fromBits(0x3e800000u),
                                        sumPowers, bandCount);
    (void)SubtractPamFloatBuffersNative(second0, first0, firstScratch, sampleCount, backend);
    (void)SubtractPamFloatBuffersNative(second1, first1, secondScratch, sampleCount, backend);
    (void)SumSquaredPamFloatBuffers(firstScratch, secondScratch,
                                               firstScratch, sampleCount);
    begin = 0;
    for (std::int32_t band = 0; band < bandCount; ++band) {
        const std::int32_t end = boundaries[band + 1] >> shift;
        (void)SumPsychoacousticFloatRange(firstScratch + begin,
            static_cast<std::uint32_t>(sub32(end, begin)), differencePowers + band);
        begin = end;
    }
    (void)ScalePamFloatBufferSelectorZero(differencePowers, fromBits(0x3e800000u),
                                        differencePowers, bandCount);
    binaryUnit<BinaryOperation::minimum>(sumPowers, differencePowers, firstScratch, bandCount);
    binaryUnit<BinaryOperation::maximum>(sumPowers, differencePowers, secondScratch, bandCount);
}

// Original 3FB120: +1, reverse divide, +1; then native minimum, conditional
// SQRTSS scale and the forward DWORD copy into the other output plane.
void limitPairBandValues(const float* minimumPower, const float* comparisonPower,
                         std::int32_t count, const float* firstModel,
                         const float* secondModel, float* firstOutput,
                         float* secondOutput) noexcept
{
    (void)AddPamFloatConstantSelectorZero(comparisonPower, 1.0f, secondOutput, count);
    binaryUnit<BinaryOperation::reverseDivide>(secondOutput, minimumPower, secondOutput, count);
    (void)AddPamFloatConstantSelectorZero(secondOutput, 1.0f, secondOutput, count);
    binaryUnit<BinaryOperation::minimum>(firstModel, secondModel, firstOutput, count);
    for (std::int32_t index = 0; index < count; ++index) {
        const float value = firstOutput[index];
        if (value < minimumPower[index]) {
            const float factor = EvaluatePamNonnegativeSqrtSelectorZero(
                divide(1.0f, secondOutput[index]));
            firstOutput[index] = multiply(factor, value);
        }
    }
    for (std::int32_t index = 0; index < count; ++index)
        write(secondOutput, static_cast<std::int64_t>(index) * 4,
              read<std::uint32_t>(firstOutput, static_cast<std::int64_t>(index) * 4));
}

// Original 3FB080. The scaled sum is completed before the difference rereads
// either source. Native 002320 receives (second, first), hence first-second.
void transformPairSamples(std::int32_t count, const float* first,
                          const float* second, float* sum,
                          float* difference) noexcept
{
    const std::int32_t backend = NativeAnalysisBackendSelector();
    (void)AddPamFloatBuffersNative(first, second, sum, count, backend);
    (void)ScalePamFloatBufferSelectorZero(sum, fromBits(0x3f000000u), sum, count);
    (void)SubtractPamFloatBuffersNative(second, first, difference, count, backend);
    (void)ScalePamFloatBufferSelectorZero(difference, fromBits(0x3f000000u), difference, count);
}

void* processPairModel(void* pair, const void* channelSlots, const void* blockSlots,
                       const float* firstSamples, const float* secondSamples,
                       float* firstCandidate, float* secondCandidate,
                       std::int32_t mode, const void* channelConfiguration,
                       std::int32_t selectionMode, const void* parameters,
                       std::int32_t cpuSelector) noexcept
{
    void* const payload = read<void*>(pair, 0x10);
    if (mode >= 0 && mode <= 3) {
        if (selectionMode == 0) {
            const void* const firstChannel = read<const void*>(channelSlots, 0);
            const void* const secondChannel = read<const void*>(channelSlots, 8);
            if (mode == 2) {
                alignas(16) float firstScratch[128];
                alignas(16) float secondScratch[128];
                const std::int32_t count = read<std::int32_t>(parameters, 0x30);
                const auto* const boundaries = read<const std::int32_t*>(parameters, 0x20);
                for (std::int32_t row = 0; row < 8; ++row) {
                    const std::int64_t pointerOffset = row * 0x10;
                    const std::int64_t rowOffset = row * 0x3c;
                    buildPairBandPowers(
                        read<const float*>(firstChannel, 0x158 + pointerOffset),
                        read<const float*>(firstChannel, 0x160 + pointerOffset),
                        read<const float*>(secondChannel, 0x158 + pointerOffset),
                        read<const float*>(secondChannel, 0x160 + pointerOffset), count,
                        boundaries, 8, floats(payload, 0x1e0 + rowOffset),
                        floats(payload, 0x780 + rowOffset), firstScratch, secondScratch);
                    limitPairBandValues(firstScratch, secondScratch, count,
                        floats(read<const void*>(blockSlots, 0), 0x7ec + rowOffset),
                        floats(read<const void*>(blockSlots, 8), 0x7ec + rowOffset),
                        floats(payload, rowOffset), floats(payload, 0x5a0 + rowOffset));
                }
            } else {
                const std::int32_t count = read<std::int32_t>(parameters, 0x2c);
                buildPairBandPowers(
                    read<const float*>(firstChannel, 0x148),
                    read<const float*>(firstChannel, 0x150),
                    read<const float*>(secondChannel, 0x148),
                    read<const float*>(secondChannel, 0x150), count,
                    read<const std::int32_t*>(parameters, 0x18), 1,
                    floats(payload, 0x1e0), floats(payload, 0x780),
                    firstCandidate, secondCandidate);
                limitPairBandValues(firstCandidate, secondCandidate, count,
                    floats(read<const void*>(blockSlots, 0), 0x7ec),
                    floats(read<const void*>(blockSlots, 8), 0x7ec),
                    floats(payload, 0), floats(payload, 0x5a0));
            }
        }
        const void* const plan = read<const void*>(channelConfiguration,
                                                   mode == 2 ? 0x28 : 0x20);
        const std::int32_t sampleCount = read<std::uint16_t>(read<const void*>(plan, 0), 0);
        transformPairSamples(mode == 2 ? sampleCount * 8 : sampleCount,
                             firstSamples, secondSamples, firstCandidate, secondCandidate);
    }
    const auto& modelData = GetNativePsychoacousticModelStaticData();
    const PamSidePayloadScales scales = {
        fromBits(modelData.word_1806372a8), fromBits(modelData.word_180635b7c)};
    const auto segmentKernel = cpuSelector > 0 ? PamSegmentSumKernel::fourLane
                                                : PamSegmentSumKernel::scalar;
    PreparePamSidePayloadSelectorZero(firstCandidate, floats(payload, 0),
        read<PamSidePayloadRecord*>(payload, 0xb40), channelConfiguration,
        mode, 0, segmentKernel, scales);
    PreparePamSidePayloadSelectorZero(secondCandidate, floats(payload, 0x5a0),
        read<PamSidePayloadRecord*>(payload, 0xb48), channelConfiguration,
        mode, 0, segmentKernel, scales);
    return nullptr;
}

// Original 3E2A40, reusing the actual reorder/trim primitives. The actual
// frame's third argument is 1024, as required by FinalizePamWorkDescriptor.
void finalizePairWork(void* work, const void* sideRecord) noexcept
{
    const std::uint16_t* shortDescriptor = nullptr;
    if (read<std::int32_t>(work, 0x5c0) == 2) {
        const void* const plan = read<const void*>(read<const void*>(sideRecord, 0), 0x30);
        shortDescriptor = read<const std::uint16_t*>(plan, 0);
    }
    (void)FinalizePamWorkDescriptor(work, shortDescriptor);
}

}  // namespace

void UpdatePsychoacousticPairGroups(void* nativeCore,
                                   const void* nativeToolState) noexcept
{
    if (read<std::int32_t>(nativeCore, 0) <= 1)
        return;
    for (std::int32_t index = 0; index < read<std::int32_t>(nativeCore, 0x23c); ++index) {
        void* const pair = read<void*>(nativeCore, 0x240 + static_cast<std::int64_t>(index) * 8);
        bool compatible = read<std::uint8_t>(pair, 9) == 1;
        if (compatible) {
            const std::int32_t first = read<std::int32_t>(pair, 0);
            const std::int32_t second = read<std::int32_t>(pair, 4);
            compatible = read<std::int32_t>(nativeCore, 0x190 + static_cast<std::int64_t>(first) * 4) ==
                read<std::int32_t>(nativeCore, 0x190 + static_cast<std::int64_t>(second) * 4) &&
                read<std::int32_t>(read<const void*>(nativeCore, 0x10 + static_cast<std::int64_t>(first) * 8), 0x23c) ==
                read<std::int32_t>(read<const void*>(nativeCore, 0x10 + static_cast<std::int64_t>(second) * 8), 0x23c);
            if (compatible) {
                const void* const selection = selectionPayload(nativeToolState, first, second);
                const std::int32_t selectionMode = selection == nullptr ? 0 : read<std::int32_t>(selection, 0x1f0);
                const std::uint8_t flag = updatePairGroups(
                    at(nativeCore, 0x90), at(nativeCore, 0x10), at(nativeCore, 0x190), pair,
                    at(read<const void*>(nativeCore, 8), 8), selectionMode);
                write(read<void*>(nativeCore, 0x240 + static_cast<std::int64_t>(index) * 8), 8, flag);
            }
        }
        if (!compatible && read<std::int32_t>(nativeCore, 0x290) != 0x27)
            write(pair, 8, std::uint8_t{0});
    }
}

void* UpdatePsychoacousticPairModelOutputs(
    void* nativeCore, const void* nativeToolState,
    FrameAssemblyErrorFactory createError,
    FrameAssemblyErrorReporter reportError, std::int32_t cpuSelector) noexcept
{
    for (std::int32_t index = 0; index < read<std::int32_t>(nativeCore, 0x23c); ++index) {
        void* const pair = read<void*>(nativeCore, 0x240 + static_cast<std::int64_t>(index) * 8);
        if (read<std::uint8_t>(pair, 8) == 0 ||
            (read<std::uint8_t>(pair, 10) == 0 && read<std::uint8_t>(pair, 11) == 0))
            continue;
        const std::int32_t first = read<std::int32_t>(pair, 0);
        const std::int32_t second = read<std::int32_t>(pair, 4);
        const std::int64_t firstPointer = static_cast<std::int64_t>(first) * 8;
        const std::int64_t secondPointer = static_cast<std::int64_t>(second) * 8;
        write(read<void*>(nativeCore, 0x150 + firstPointer), 0x5b8, std::uint8_t{0});
        write(read<void*>(nativeCore, 0x150 + secondPointer), 0x5b8, std::uint8_t{0});
        if (read<std::int32_t>(nativeCore, 0x190 + static_cast<std::int64_t>(first) * 4) !=
            read<std::int32_t>(nativeCore, 0x190 + static_cast<std::int64_t>(second) * 4))
            return createError(kSourceFile, 0x5a7, nullptr,
                               "left and right channel have different blocktype");
        const void* const configuration = read<const void*>(nativeCore, 8);
        const void* const selection = selectionPayload(nativeToolState, first, second);
        void* const error = processPairModel(pair, at(nativeCore, 0x10 + firstPointer),
            at(nativeCore, 0x90 + firstPointer),
            read<const float*>(read<const void*>(nativeCore, 0x110 + firstPointer), 0),
            read<const float*>(read<const void*>(nativeCore, 0x110 + secondPointer), 0),
            read<float*>(read<const void*>(nativeCore, 0x150 + firstPointer), 0),
            read<float*>(read<const void*>(nativeCore, 0x150 + secondPointer), 0),
            read<std::int32_t>(nativeCore, 0x190 + static_cast<std::int64_t>(first) * 4),
            at(configuration, 0x10 + static_cast<std::int64_t>(first) * 0x30),
            read<std::int32_t>(selection, 0x1f0), read<const void*>(configuration, 8),
            cpuSelector);
        if (error != nullptr)
            return reportError(kSourceFile, 0x5cc, nullptr, error);
        const std::int32_t mode = read<std::int32_t>(nativeCore,
            0x190 + static_cast<std::int64_t>(first) * 4);
        const std::uint8_t shortFlag = mode == 2;
        const std::uint64_t metadata = read<std::uint64_t>(nativeCore,
            0x50 + static_cast<std::int64_t>(index) * 8);
        const void* currentPair = read<const void*>(nativeCore, 0x240 + static_cast<std::int64_t>(index) * 8);
        (void)PreparePamWorkDescriptor(read<void*>(nativeCore, 0x150 + firstPointer),
            read<const void*>(nativeCore, 8), 1, read<const void*>(nativeCore, 0x10 + firstPointer),
            read<const void*>(read<const void*>(currentPair, 0x10), 0xb40), metadata, mode, 1, shortFlag);
        currentPair = read<const void*>(nativeCore, 0x240 + static_cast<std::int64_t>(index) * 8);
        (void)PreparePamWorkDescriptor(read<void*>(nativeCore, 0x150 + secondPointer),
            read<const void*>(nativeCore, 8), 1, read<const void*>(nativeCore, 0x10 + secondPointer),
            read<const void*>(read<const void*>(currentPair, 0x10), 0xb48),
            read<std::uint64_t>(nativeCore, 0x50 + static_cast<std::int64_t>(index) * 8),
            read<std::int32_t>(nativeCore, 0x190 + static_cast<std::int64_t>(second) * 4), 1, shortFlag);
        currentPair = read<const void*>(nativeCore, 0x240 + static_cast<std::int64_t>(index) * 8);
        finalizePairWork(read<void*>(nativeCore, 0x150 + firstPointer),
            read<const void*>(read<const void*>(currentPair, 0x10), 0xb40));
        currentPair = read<const void*>(nativeCore, 0x240 + static_cast<std::int64_t>(index) * 8);
        finalizePairWork(read<void*>(nativeCore, 0x150 + secondPointer),
            read<const void*>(read<const void*>(currentPair, 0x10), 0xb48));
        void* const firstWork = read<void*>(nativeCore, 0x150 + firstPointer);
        void* const secondWork = read<void*>(nativeCore, 0x150 + secondPointer);
        const std::int32_t firstColumns = read<std::int32_t>(firstWork, 0x5d0);
        std::int32_t columns = read<std::int32_t>(secondWork, 0x5d0);
        if (columns < firstColumns)
            columns = firstColumns;
        write(firstWork, 0x5d0, columns);
        write(secondWork, 0x5d0, columns);
    }
    return nullptr;
}

}  // namespace catb::aac::recovered
