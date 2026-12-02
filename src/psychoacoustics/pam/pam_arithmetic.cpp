// CPU-specific SSE/AVX implementation preserved verbatim and disabled.
// The ordinary scalar implementation is in pam_arithmetic_scalar.cpp.
#if 0


#include "pam_indexed_scaling.h"

#include <cstdint>
#include <cstring>
#include <immintrin.h>

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(float) == 4);
static_assert(sizeof(std::int32_t) == 4);

constexpr std::int32_t kMaximumInteger = 0x7fffffff;
constexpr std::int32_t kMinimumInteger = -0x7fffffff - 1;

struct BlockRange {
    std::uint64_t prefix = 0;
    std::uint64_t end = 0;
};

BlockRange alignedBlocks(const void* address, std::uint64_t count,
                         std::uint32_t blockLength) noexcept
{
    if (count < blockLength)
        return {};
    const std::uint32_t misalignment = static_cast<std::uint32_t>(
        reinterpret_cast<std::uintptr_t>(address) & 0xfu);
    if ((misalignment & 3u) != 0)
        return {};
    const std::uint32_t prefix = misalignment == 0
        ? 0u : (16u - misalignment) >> 2;
    if (count < static_cast<std::uint64_t>(prefix) + blockLength)
        return {};
    return {prefix, count - ((count - prefix) & (blockLength - 1u))};
}

const unsigned char* wordAddress(const void* base, std::uint64_t index) noexcept
{
    return static_cast<const unsigned char*>(base) + index * 4;
}

unsigned char* wordAddress(void* base, std::uint64_t index) noexcept
{
    return static_cast<unsigned char*>(base) + index * 4;
}

std::int32_t loadWord(const void* base, std::uint64_t index) noexcept
{
    std::int32_t value;
    std::memcpy(&value, wordAddress(base, index), sizeof(value));
    return value;
}

void storeWord(void* base, std::uint64_t index, std::int32_t value) noexcept
{
    std::memcpy(wordAddress(base, index), &value, sizeof(value));
}

__m128 loadScalar(const void* base, std::uint64_t index) noexcept
{
    float value;
    std::memcpy(&value, wordAddress(base, index), sizeof(value));
    return _mm_set_ss(value);
}

void storeScalar(void* base, std::uint64_t index, __m128 value) noexcept
{
    const float scalar = _mm_cvtss_f32(value);
    std::memcpy(wordAddress(base, index), &scalar, sizeof(scalar));
}

bool isAlignedWord(const void* base, std::uint64_t index) noexcept
{
    return (reinterpret_cast<std::uintptr_t>(wordAddress(base, index)) & 0xfu) == 0;
}

__m128 loadPackedFloats(const void* base, std::uint64_t index,
                        bool aligned) noexcept
{
    const auto* address = reinterpret_cast<const float*>(wordAddress(base, index));
    return aligned ? _mm_load_ps(address) : _mm_loadu_ps(address);
}

void storePackedFloats(void* base, std::uint64_t index, __m128 value) noexcept
{
    _mm_store_ps(reinterpret_cast<float*>(wordAddress(base, index)), value);
}

__m128 addScalar(__m128 first, __m128 second) noexcept
{
#if defined(__GNUC__) && (defined(__i386__) || defined(__x86_64__))
    __asm__ volatile("addss %1, %0" : "+x"(first) : "x"(second));
    return first;
#else
    return _mm_add_ss(first, second);
#endif
}

__m128 addPacked(__m128 first, __m128 second) noexcept
{
#if defined(__GNUC__) && (defined(__i386__) || defined(__x86_64__))
    __asm__ volatile("addps %1, %0" : "+x"(first) : "x"(second));
    return first;
#else
    return _mm_add_ps(first, second);
#endif
}

bool orderedZero(float value) noexcept
{
    const int equal = _mm_ucomieq_ss(_mm_set_ss(value), _mm_setzero_ps());
    std::uint32_t bits;
    std::memcpy(&bits, &value, sizeof(bits));
    return equal != 0 && (bits & 0x7fffffffu) <= 0x7f800000u;
}

float floatFromBits(std::uint32_t bits) noexcept
{
    float value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

std::int32_t truncateScalar(__m128 sample) noexcept
{
    // Captured 643D90 / 643D98; the packed limits repeat the same bit patterns.
    const __m128 upper = _mm_set_ss(floatFromBits(0x4effffffu));
    if (_mm_comigt_ss(sample, upper) != 0)
        return kMaximumInteger;
    const __m128 lower = _mm_set_ss(floatFromBits(0xcf000000u));
    const __m128 clampedLow = _mm_max_ss(lower, sample);
    const __m128 clamped = _mm_min_ss(upper, clampedLow);
    return _mm_cvttss_si32(clamped);
}

std::int32_t saturatingAdd(std::int32_t input, std::int32_t value) noexcept
{
    const std::int64_t sum = static_cast<std::int64_t>(input) + value;
    if (sum > kMaximumInteger)
        return kMaximumInteger;
    if (sum < kMinimumInteger)
        return kMinimumInteger;
    return static_cast<std::int32_t>(sum);
}

__m128i saturatingAddPacked(__m128i input, __m128i value) noexcept
{
    const __m128i sum = _mm_add_epi32(input, value);
    const __m128i overflow = _mm_srai_epi32(_mm_and_si128(
        _mm_xor_si128(input, sum), _mm_xor_si128(value, sum)), 31);
    const __m128i limit = _mm_xor_si128(_mm_srai_epi32(input, 31),
                                       _mm_set1_epi32(kMaximumInteger));
    return _mm_or_si128(_mm_and_si128(overflow, limit),
                         _mm_andnot_si128(overflow, sum));
}

std::int32_t copyWordsForward(const void* source, void* destination,
                              std::int32_t count) noexcept
{
    // Unity in the recovered 1BD0 kernel reaches the same 2510/54C0 byte-copy
    // path and preserves DWORD bits, including when the storage contains ints.
    return ScalePamFloatBufferSelectorZero(static_cast<const float*>(source),
        1.0f, static_cast<float*>(destination), count);
}

#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
__attribute__((target("avx")))
#endif
void combineAvx16(const float* const first, const float* const second,
                  float* const destination, const std::uint32_t index,
                  const bool subtract) noexcept
{
    __m256 firstValues[2];
    __m256 secondValues[2];
    if (subtract) {
        secondValues[0] = _mm256_loadu_ps(second + index);
        secondValues[1] = _mm256_loadu_ps(second + index + 8);
        firstValues[0] = _mm256_loadu_ps(first + index);
        firstValues[1] = _mm256_loadu_ps(first + index + 8);
    } else {
        firstValues[0] = _mm256_loadu_ps(first + index);
        firstValues[1] = _mm256_loadu_ps(first + index + 8);
        secondValues[0] = _mm256_loadu_ps(second + index);
        secondValues[1] = _mm256_loadu_ps(second + index + 8);
    }
    const __m256 results[2] = {
        subtract ? _mm256_sub_ps(secondValues[0], firstValues[0])
                 : _mm256_add_ps(firstValues[0], secondValues[0]),
        subtract ? _mm256_sub_ps(secondValues[1], firstValues[1])
                 : _mm256_add_ps(firstValues[1], secondValues[1])};
    _mm256_storeu_ps(destination + index, results[0]);
    _mm256_storeu_ps(destination + index + 8, results[1]);
}

#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
__attribute__((target("avx")))
#endif
void combineAvx8(const float* const first, const float* const second,
                 float* const destination, const std::uint32_t index,
                 const bool subtract) noexcept
{
    __m256 firstValues;
    __m256 secondValues;
    if (subtract) {
        secondValues = _mm256_loadu_ps(second + index);
        firstValues = _mm256_loadu_ps(first + index);
    } else {
        firstValues = _mm256_loadu_ps(first + index);
        secondValues = _mm256_loadu_ps(second + index);
    }
    const __m256 result = subtract
        ? _mm256_sub_ps(secondValues, firstValues)
        : _mm256_add_ps(firstValues, secondValues);
    _mm256_storeu_ps(destination + index, result);
}

std::int32_t combinePamFloatBuffersBackendSix(
    const float* const first, const float* const second,
    float* const destination, const std::int32_t count,
    const bool subtract) noexcept
{
    if (first == nullptr || second == nullptr || destination == nullptr)
        return -8;
    if (count <= 0)
        return -6;

    const std::uint32_t length = static_cast<std::uint32_t>(count);
    std::uint32_t prefix = 0;
    std::uint32_t vectorEnd = 0;
    bool scalarOnly = false;
    if (length < 16u) {
        scalarOnly = true;
    } else if (length < 0x39u) {
        vectorEnd = length & 0xfffffff0u;
    } else {
        const std::uint32_t destinationMisalignment =
            static_cast<std::uint32_t>(reinterpret_cast<std::uintptr_t>(destination) & 0x1fu);
        if (destinationMisalignment != 0) {
            if ((destinationMisalignment & 3u) != 0) {
                scalarOnly = true;
            } else {
                prefix = (0x20u - destinationMisalignment) >> 2;
            }
        }
        if (!scalarOnly && length < prefix + 16u)
            scalarOnly = true;
        if (!scalarOnly)
            vectorEnd = length - ((length - prefix) & 0xfu);
    }

    auto scalarAt = [&](const std::uint32_t index) {
        if (subtract) {
            const __m128 secondValue = loadScalar(second, index);
            const __m128 firstValue = loadScalar(first, index);
            storeScalar(destination, index, _mm_sub_ss(secondValue, firstValue));
        } else {
            const __m128 firstValue = loadScalar(first, index);
            const __m128 secondValue = loadScalar(second, index);
            storeScalar(destination, index, _mm_add_ss(firstValue, secondValue));
        }
    };
    if (scalarOnly) {
        for (std::uint32_t index = 0; index < length; ++index)
            scalarAt(index);
        return 0;
    }

    for (std::uint32_t index = 0; index < prefix; ++index)
        scalarAt(index);
    for (std::uint32_t index = prefix; index < vectorEnd; index += 16)
        combineAvx16(first, second, destination, index, subtract);

    const std::uint32_t tailCount = length - vectorEnd;
    const std::uint32_t packedTail = tailCount & 0xfffffff8u;
    for (std::uint32_t offset = 0; offset < packedTail; offset += 8)
        combineAvx8(first, second, destination, vectorEnd + offset, subtract);
    for (std::uint32_t index = vectorEnd + packedTail; index < length; ++index)
        scalarAt(index);
    return 0;
}

}  // namespace

std::int32_t FillPamWordsSelectorZero(
    std::int32_t value, std::int32_t* destination,
    std::int32_t count) noexcept
{
    if (destination == nullptr)
        return -8;
    if (count <= 0)
        return -6;

    const std::uint64_t length = static_cast<std::uint32_t>(count);
    const std::uint64_t bulkEnd = length & ~std::uint64_t{7};
    for (std::uint64_t index = 0; index < bulkEnd; index += 8) {
        for (std::uint32_t lane = 0; lane < 8; ++lane)
            storeWord(destination, index + lane, value);
    }

    unsigned char* const tail = wordAddress(destination, bulkEnd);
    const std::uint64_t tailCount = length - bulkEnd;
    const BlockRange blocks = alignedBlocks(tail, tailCount, 4);
    std::uint64_t index = 0;
    for (; index < blocks.prefix; ++index)
        storeWord(tail, index, value);
    const __m128i packedValue = _mm_set1_epi32(value);
    for (; index < blocks.end; index += 4)
        _mm_store_si128(reinterpret_cast<__m128i*>(wordAddress(tail, index)), packedValue);
    for (; index < tailCount; ++index)
        storeWord(tail, index, value);
    return 0;
}

std::int32_t AddPamFloatConstantSelectorZero(
    const float* source, float value, float* destination,
    std::int32_t count) noexcept
{
    if (source == nullptr || destination == nullptr)
        return -8;
    if (count <= 0)
        return -6;
    if (orderedZero(value))
        return copyWordsForward(source, destination, count);

    const std::uint64_t length = static_cast<std::uint32_t>(count);
    const BlockRange blocks = alignedBlocks(destination, length, 8);
    const __m128 scalarValue = _mm_set_ss(value);
    std::uint64_t index = 0;
    for (; index < blocks.prefix; ++index)
        storeScalar(destination, index, addScalar(loadScalar(source, index), scalarValue));

    if (index < blocks.end) {
        const bool sourceAligned = isAlignedWord(source, blocks.prefix);
        const __m128 packedValue = _mm_set1_ps(value);
        do {
            const __m128 first = loadPackedFloats(source, index, sourceAligned);
            const __m128 second = loadPackedFloats(source, index + 4, sourceAligned);
            const __m128 firstSum = addPacked(first, packedValue);
            const __m128 secondSum = addPacked(second, packedValue);
            storePackedFloats(destination, index, firstSum);
            storePackedFloats(destination, index + 4, secondSum);
            index += 8;
        } while (index < blocks.end);
    }
    for (; index < length; ++index)
        storeScalar(destination, index, addScalar(loadScalar(source, index), scalarValue));
    return 0;
}

std::int32_t AddPamFloatBuffersSelectorZero(
    const float* first, const float* second, float* destination,
    std::int32_t count) noexcept
{
    if (first == nullptr || second == nullptr || destination == nullptr)
        return -8;
    if (count <= 0)
        return -6;

    const std::uint64_t length = static_cast<std::uint32_t>(count);
    const BlockRange blocks = alignedBlocks(destination, length, 8);
    std::uint64_t index = 0;
    for (; index < blocks.prefix; ++index) {
        const __m128 firstValue = loadScalar(first, index);
        const __m128 secondValue = loadScalar(second, index);
        storeScalar(destination, index, addScalar(firstValue, secondValue));
    }
    if (index < blocks.end) {
        const bool secondAligned = isAlignedWord(second, blocks.prefix);
        do {
            const __m128 firstLow = loadPackedFloats(first, index, false);
            const __m128 firstHigh = loadPackedFloats(first, index + 4, false);
            const __m128 secondLow = loadPackedFloats(second, index, secondAligned);
            const __m128 secondHigh = loadPackedFloats(second, index + 4, secondAligned);
            const __m128 lowSum = addPacked(firstLow, secondLow);
            const __m128 highSum = addPacked(firstHigh, secondHigh);
            storePackedFloats(destination, index, lowSum);
            storePackedFloats(destination, index + 4, highSum);
            index += 8;
        } while (index < blocks.end);
    }
    for (; index < length; ++index) {
        const __m128 firstValue = loadScalar(first, index);
        const __m128 secondValue = loadScalar(second, index);
        storeScalar(destination, index, addScalar(firstValue, secondValue));
    }
    return 0;
}

std::int32_t SubtractPamFloatBuffersSelectorZero(
    const float* first, const float* second, float* destination,
    std::int32_t count) noexcept
{
    if (first == nullptr || second == nullptr || destination == nullptr)
        return -8;
    if (count <= 0)
        return -6;

    const std::uint64_t length = static_cast<std::uint32_t>(count);
    const BlockRange blocks = alignedBlocks(destination, length, 8);
    std::uint64_t index = 0;
    for (; index < blocks.prefix; ++index)
        storeScalar(destination, index, _mm_sub_ss(
            loadScalar(second, index), loadScalar(first, index)));
    if (index < blocks.end) {
        const bool firstAligned = isAlignedWord(first, blocks.prefix);
        do {
            const __m128 secondLow = loadPackedFloats(second, index, false);
            const __m128 secondHigh = loadPackedFloats(second, index + 4, false);
            const __m128 firstLow = loadPackedFloats(first, index, firstAligned);
            const __m128 firstHigh = loadPackedFloats(first, index + 4, firstAligned);
            const __m128 lowDifference = _mm_sub_ps(secondLow, firstLow);
            const __m128 highDifference = _mm_sub_ps(secondHigh, firstHigh);
            storePackedFloats(destination, index, lowDifference);
            storePackedFloats(destination, index + 4, highDifference);
            index += 8;
        } while (index < blocks.end);
    }
    for (; index < length; ++index)
        storeScalar(destination, index, _mm_sub_ss(
            loadScalar(second, index), loadScalar(first, index)));
    return 0;
}

std::int32_t AddPamFloatBuffersNative(
    const float* const first, const float* const second,
    float* const destination, const std::int32_t count,
    const std::int32_t backendSelector) noexcept
{
    if (backendSelector == 0)
        return AddPamFloatBuffersSelectorZero(first, second, destination, count);
    if (backendSelector == 6)
        return combinePamFloatBuffersBackendSix(
            first, second, destination, count, false);
    return -15;
}

std::int32_t SubtractPamFloatBuffersNative(
    const float* const first, const float* const second,
    float* const destination, const std::int32_t count,
    const std::int32_t backendSelector) noexcept
{
    if (backendSelector == 0)
        return SubtractPamFloatBuffersSelectorZero(
            first, second, destination, count);
    if (backendSelector == 6)
        return combinePamFloatBuffersBackendSix(
            first, second, destination, count, true);
    return -15;
}

std::int32_t ConvertPamFloatsToIntegersSelectorZero(
    const float* source, std::int32_t* destination,
    std::int32_t count) noexcept
{
    if (source == nullptr || destination == nullptr)
        return -8;
    if (count <= 0)
        return -6;

    const std::uint64_t length = static_cast<std::uint32_t>(count);
    const BlockRange blocks = alignedBlocks(source, length, 4);
    std::uint64_t index = 0;
    for (; index < blocks.prefix; ++index)
        storeWord(destination, index, truncateScalar(loadScalar(source, index)));

    if (index < blocks.end) {
        const bool destinationAligned = isAlignedWord(destination, blocks.prefix);
        const __m128 lower = _mm_set1_ps(floatFromBits(0xcf000000u));
        const __m128 upper = _mm_set1_ps(floatFromBits(0x4effffffu));
        const __m128i maximum = _mm_set1_epi32(kMaximumInteger);
        do {
            const __m128 samples = loadPackedFloats(source, index, true);
            const __m128 clampedLow = _mm_max_ps(lower, samples);
            const __m128 clamped = _mm_min_ps(upper, clampedLow);
            const __m128i overflow = _mm_castps_si128(_mm_cmplt_ps(upper, samples));
            const __m128i converted = _mm_cvttps_epi32(clamped);
            const __m128i result = _mm_or_si128(_mm_and_si128(maximum, overflow),
                                               _mm_andnot_si128(overflow, converted));
            auto* const output = reinterpret_cast<__m128i*>(wordAddress(destination, index));
            if (destinationAligned)
                _mm_store_si128(output, result);
            else
                _mm_storeu_si128(output, result);
            index += 4;
        } while (index < blocks.end);
    }
    for (; index < length; ++index)
        storeWord(destination, index, truncateScalar(loadScalar(source, index)));
    return 0;
}

std::int32_t AddPamIntegerConstantSelectorZero(
    const std::int32_t* source, std::int32_t value,
    std::int32_t* destination, std::int32_t count) noexcept
{
    if (source == nullptr || destination == nullptr)
        return -8;
    if (count <= 0)
        return -6;
    if (value == 0)
        return copyWordsForward(source, destination, count);

    const std::uint64_t length = static_cast<std::uint32_t>(count);
    const BlockRange blocks = alignedBlocks(destination, length, 4);
    std::uint64_t index = 0;
    for (; index < blocks.prefix; ++index)
        storeWord(destination, index, saturatingAdd(loadWord(source, index), value));

    if (index < blocks.end) {
        const bool sourceAligned = isAlignedWord(source, blocks.prefix);
        const __m128i packedValue = _mm_set1_epi32(value);
        do {
            const auto* const input = reinterpret_cast<const __m128i*>(wordAddress(source, index));
            const __m128i values = sourceAligned
                ? _mm_load_si128(input) : _mm_loadu_si128(input);
            const __m128i result = saturatingAddPacked(values, packedValue);
            _mm_store_si128(reinterpret_cast<__m128i*>(wordAddress(destination, index)), result);
            index += 4;
        } while (index < blocks.end);
    }
    for (; index < length; ++index)
        storeWord(destination, index, saturatingAdd(loadWord(source, index), value));
    return 0;
}

std::int32_t ApplyPamFloatGateSelectorZero(
    float* values, std::int32_t count, float gate,
    std::int32_t mode) noexcept
{
    if (values == nullptr)
        return -8;
    if (count <= 0)
        return -6;
    if (mode != 0 && mode != 4)
        return -5;

    const std::uint64_t length = static_cast<std::uint32_t>(count);
    const __m128 gateValue = _mm_set_ss(gate);
    for (std::uint64_t index = 0; index < length; ++index) {
        const __m128 input = loadScalar(values, index);
        const __m128 result = mode == 4
            ? _mm_min_ss(gateValue, input) : _mm_max_ss(gateValue, input);
        storeScalar(values, index, result);
    }
    return 0;
}

}  // namespace catb::aac::recovered
#endif
