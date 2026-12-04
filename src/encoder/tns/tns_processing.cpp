#include "tns_processing.h"

#include "tns_filter.h"
#include "tns_scalar_math.h"
#include "backend_six_runtime.h"
#include "detail/portable_numeric.h"

#include <array>
#include <cfloat>
#include <cstddef>
#include <cstdint>
#include <cstring>
// #include <emmintrin.h>  // Retained, disabled with the ISA-specific code.
// #include <immintrin.h>

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(float) == 4);
static_assert(sizeof(void*) == 8);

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

#if 0  // Retained x86 scalar arithmetic; ordinary C++ follows.
float add(float first, float second) noexcept
{
    return _mm_cvtss_f32(_mm_add_ss(_mm_set_ss(first), _mm_set_ss(second)));
}

float multiply(float first, float second) noexcept
{
    return _mm_cvtss_f32(_mm_mul_ss(_mm_set_ss(first), _mm_set_ss(second)));
}

float divide(float first, float second) noexcept
{
    return _mm_cvtss_f32(_mm_div_ss(_mm_set_ss(first), _mm_set_ss(second)));
}

float subtract(float first, float second) noexcept
{
    return _mm_cvtss_f32(_mm_sub_ss(_mm_set_ss(first), _mm_set_ss(second)));
}

float fromInt(std::int32_t value) noexcept
{
    return _mm_cvtss_f32(_mm_cvtsi32_ss(_mm_setzero_ps(), value));
}

float fromDouble(double value) noexcept
{
    return _mm_cvtss_f32(_mm_cvtsd_ss(_mm_setzero_ps(), _mm_set_sd(value)));
}

float negateBits(float value) noexcept
{
    return _mm_cvtss_f32(_mm_xor_ps(_mm_set_ss(value),
        _mm_castsi128_ps(_mm_set1_epi32(signedBits(0x80000000u)))));
}

#endif

float add(float first, float second) noexcept
{
    return detail::AddFloat32(first, second);
}
float multiply(float first, float second) noexcept
{
    return detail::MultiplyFloat32(first, second);
}
float divide(float first, float second) noexcept
{
    return detail::DivideFloat32(first, second);
}
float subtract(float first, float second) noexcept
{
    return detail::SubtractFloat32(first, second);
}
float fromInt(std::int32_t value) noexcept
{
    return static_cast<float>(value);
}
float fromDouble(double value) noexcept
{
    return static_cast<float>(value);
}
float negateBits(float value) noexcept
{
    return fromBits(read<std::uint32_t>(&value, 0) ^ 0x80000000u);
}

// Captured C538..C57F, preserving the original four indexed base addresses,
// their shared entries and padding. Resolution is the native value 3 or 4.
constexpr std::uint32_t kQuantizationWords[] = {
    0x00000000u, 0x00000000u, 0x3f747645u, 0x400e9a53u,
    0x4098c9ebu, 0x411de1b7u, 0x3fcbb7e4u, 0x403758b4u,
    0x40ad291bu, 0x4128114fu, 0x3f860a92u, 0x3ee5c8fau,
    0x3e567750u, 0x3dcf8c3du, 0x3f20d97cu, 0x3eb2b8c2u,
    0x3e3d3c1au, 0x3dc2f81au};

float quantizationScale(std::int32_t resolution, bool negative,
                        bool inverse) noexcept
{
    const std::int32_t base = (inverse ? 8 : 0) + (negative ? 4 : 0);
    return fromBits(kQuantizationWords[base + resolution]);
}

float shortEnergyGate() noexcept
{
    return fromBits(0x400ccccdu);
}

// Original 0021D0 -> 0098E0 -> 026DB0. Alignment comes from the second
// source; the scalar prefix seeds only lane zero. The final fold is the
// original left-associated 0,4,2,6,1,5,3,7 sequence, followed by scalar tail.
float dotSelectorZero(const float* first, const float* second,
                      std::int32_t count) noexcept
{
    float value = 0.0f;
    std::int32_t index = 0;
    const std::uintptr_t address = reinterpret_cast<std::uintptr_t>(second);
    if (count >= 8 && (address & 3u) == 0u) {
        const std::int32_t prefix = (address & 15u) == 0u ? 0 :
            static_cast<std::int32_t>((16u - (address & 15u)) >> 2);
        if (prefix + 8 <= count) {
            for (; index < prefix; ++index)
                value = add(value, multiply(first[index], second[index]));
            // Retained SSE accumulation:
#if 0
            __m128 lower = _mm_set_ss(value);
            __m128 upper = _mm_setzero_ps();
            const std::int32_t end = count - ((count - prefix) & 7);
            for (; index < end; index += 8) {
                lower = _mm_add_ps(lower, _mm_mul_ps(_mm_loadu_ps(first + index),
                                                     _mm_loadu_ps(second + index)));
                upper = _mm_add_ps(upper, _mm_mul_ps(_mm_loadu_ps(first + index + 4),
                                                     _mm_loadu_ps(second + index + 4)));
            }
            alignas(16) float lanes[8];
            _mm_store_ps(lanes, lower);
            _mm_store_ps(lanes + 4, upper);
#endif
            float lanes[8] = {value};
            const std::int32_t end = count - ((count - prefix) & 7);
            for (; index < end; index += 8) {
                for (int lane = 0; lane < 8; ++lane)
                    lanes[lane] = add(lanes[lane],
                        multiply(first[index + lane], second[index + lane]));
            }
            value = add(lanes[0], lanes[4]);
            value = add(value, lanes[2]);
            value = add(value, lanes[6]);
            value = add(value, lanes[1]);
            value = add(value, lanes[5]);
            value = add(value, lanes[3]);
            value = add(value, lanes[7]);
        }
    }
    for (; index < count; ++index)
        value = add(value, multiply(first[index], second[index]));
    return value;
}

// Original 0021D0 selector-6 route 009A20 -> 029730. It aligns the second
// source to 32 bytes, seeds lane zero with the scalar prefix, accumulates
// separate 8-lane halves in 16-value blocks, then folds both halves and an
// optional 8-lane tail in the native shuffle order.
#if 0  // Retained AVX implementation.
#if defined(__GNUC__) || defined(__clang__)
__attribute__((target("avx")))
#endif
float dotSelectorSix(const float* first, const float* second,
                     std::int32_t count) noexcept
{
    float value = 0.0f;
    if (count <= 0)
        return value;

    bool scalarOnly = count < 16;
    std::int32_t prefix = 0;
    if (!scalarOnly) {
        const std::uintptr_t misalignment =
            reinterpret_cast<std::uintptr_t>(second) & 31u;
        if (misalignment != 0u) {
            if ((misalignment & 3u) != 0u) {
                scalarOnly = true;
            } else {
                prefix = static_cast<std::int32_t>((32u - misalignment) >> 2);
            }
        }
        if (!scalarOnly && count < prefix + 16)
            scalarOnly = true;
    }

    std::int32_t vectorEnd = 0;
    if (!scalarOnly) {
        for (std::int32_t index = 0; index < prefix; ++index)
            value = add(multiply(first[index], second[index]), value);
        vectorEnd = count - ((count - prefix) & 15);

        __m256 firstAccumulator = _mm256_setzero_ps();
        __m256 secondAccumulator = _mm256_setzero_ps();
        firstAccumulator = _mm256_insertf128_ps(
            firstAccumulator, _mm_set_ss(value), 0);
        for (std::int32_t index = prefix; index < vectorEnd; index += 16) {
            const __m256 firstLow = _mm256_loadu_ps(first + index);
            const __m256 firstHigh = _mm256_loadu_ps(first + index + 8);
            const __m256 lowProducts = _mm256_mul_ps(
                firstLow, _mm256_loadu_ps(second + index));
            const __m256 highProducts = _mm256_mul_ps(
                firstHigh, _mm256_loadu_ps(second + index + 8));
            firstAccumulator = _mm256_add_ps(lowProducts, firstAccumulator);
            secondAccumulator = _mm256_add_ps(highProducts, secondAccumulator);
        }
        const __m256 combined = _mm256_add_ps(firstAccumulator, secondAccumulator);
        const __m128 low = _mm256_castps256_ps128(combined);
        const __m128 high = _mm256_extractf128_ps(combined, 1);
        const __m128 firstFold = _mm_add_ps(low, high);
        const __m128 secondFold = _mm_add_ps(
            firstFold, _mm_movehl_ps(firstFold, firstFold));
        value = _mm_cvtss_f32(_mm_add_ss(
            secondFold, _mm_shuffle_ps(secondFold, secondFold, 0xF5)));
    }

    std::int32_t index = scalarOnly ? 0 : vectorEnd;
    const std::int32_t remaining = count - index;
    std::int32_t packedTail = 0;
    if (!scalarOnly && remaining >= 8) {
        __m256 tailAccumulator = _mm256_setr_ps(
            value, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f);
        packedTail = remaining & ~7;
        for (std::int32_t offset = 0; offset < packedTail; offset += 8) {
            const __m256 firstValues = _mm256_loadu_ps(first + index + offset);
            const __m256 products = _mm256_mul_ps(
                firstValues, _mm256_loadu_ps(second + index + offset));
            tailAccumulator = _mm256_add_ps(products, tailAccumulator);
        }
        const __m128 low = _mm256_castps256_ps128(tailAccumulator);
        const __m128 high = _mm256_extractf128_ps(tailAccumulator, 1);
        const __m128 firstFold = _mm_add_ps(low, high);
        const __m128 secondFold = _mm_add_ps(
            firstFold, _mm_movehl_ps(firstFold, firstFold));
        value = _mm_cvtss_f32(_mm_add_ss(
            secondFold, _mm_shuffle_ps(secondFold, secondFold, 0xF5)));
    }
    for (index += packedTail; index < count; ++index)
        value = add(multiply(first[index], second[index]), value);
    return value;
}

#endif

float foldEight(const float* lanes) noexcept
{
    const float a = add(lanes[0], lanes[4]);
    const float b = add(lanes[1], lanes[5]);
    const float c = add(lanes[2], lanes[6]);
    const float d = add(lanes[3], lanes[7]);
    return add(add(a, c), add(b, d));
}

float dotSelectorSix(const float* first, const float* second,
                     std::int32_t count) noexcept
{
    float value = 0.0f;
    if (count <= 0)
        return value;
    bool scalarOnly = count < 16;
    std::int32_t prefix = 0;
    if (!scalarOnly) {
        const auto misalignment = reinterpret_cast<std::uintptr_t>(second) & 31u;
        if ((misalignment & 3u) != 0u)
            scalarOnly = true;
        else if (misalignment != 0u)
            prefix = static_cast<std::int32_t>((32u - misalignment) >> 2);
        if (count < prefix + 16)
            scalarOnly = true;
    }
    std::int32_t index = 0;
    if (!scalarOnly) {
        for (; index < prefix; ++index)
            value = add(multiply(first[index], second[index]), value);
        float low[8] = {value};
        float high[8] = {};
        const auto end = count - ((count - prefix) & 15);
        for (; index < end; index += 16) {
            for (int lane = 0; lane < 8; ++lane) {
#if FLT_EVAL_METHOD == 0
                // Keep the two native accumulators and separate product rounding.
                const float lowProduct = first[index + lane] * second[index + lane];
                const float highProduct = first[index + 8 + lane] * second[index + 8 + lane];
                low[lane] = lowProduct + low[lane];
                high[lane] = highProduct + high[lane];
#else
                low[lane] = add(multiply(first[index + lane], second[index + lane]), low[lane]);
                high[lane] = add(multiply(first[index + 8 + lane], second[index + 8 + lane]), high[lane]);
#endif
            }
        }
        float combined[8];
        for (int lane = 0; lane < 8; ++lane)
            combined[lane] = add(low[lane], high[lane]);
        value = foldEight(combined);
        if (count - index >= 8) {
            float tail[8] = {value};
            const auto tailEnd = index + ((count - index) & ~7);
            for (; index < tailEnd; index += 8) {
                for (int lane = 0; lane < 8; ++lane)
                    tail[lane] = add(multiply(first[index + lane], second[index + lane]), tail[lane]);
            }
            value = foldEight(tail);
        }
    }
    for (; index < count; ++index)
        value = add(multiply(first[index], second[index]), value);
    return value;
}

float dotNativeBackend(const float* first, const float* second,
                       std::int32_t count) noexcept
{
    return NativeAnalysisBackendSelector() == 6
        ? dotSelectorSix(first, second, count)
        : dotSelectorZero(first, second, count);
}

// Original all-unit 3FD5B0 -> 0023C0 -> 01EEB0. The destination used by
// 3FF190 is aligned, so there is no scalar alignment prefix on this route.
void absoluteSpectrum(const float* source, float* destination,
                      std::int32_t count) noexcept
{
#if 0  // Retained packed absolute-value implementation.
    const __m128 mask = _mm_castsi128_ps(_mm_set1_epi32(0x7fffffff));
    std::int32_t index = 0;
    const std::int32_t end = count >= 8 ? count - (count & 7) : 0;
    for (; index < end; index += 8) {
        const __m128 first = _mm_loadu_ps(source + index);
        const __m128 second = _mm_loadu_ps(source + index + 4);
        _mm_store_ps(destination + index, _mm_and_ps(first, mask));
        _mm_store_ps(destination + index + 4, _mm_and_ps(second, mask));
    }
#endif
    std::int32_t index = 0;
    const std::int32_t end = count >= 8 ? count - (count & 7) : 0;
    for (; index < end; index += 8) {
        std::uint32_t values[8];
        for (int lane = 0; lane < 8; ++lane)
            values[lane] = read<std::uint32_t>(source, (index + lane) * 4LL) & 0x7fffffffu;
        for (int lane = 0; lane < 8; ++lane)
            write(destination, (index + lane) * 4LL, values[lane]);
    }
    for (; index < count; ++index)
        write(destination, static_cast<std::int64_t>(index) * 4,
            read<std::uint32_t>(source, static_cast<std::int64_t>(index) * 4) & 0x7fffffffu);
}

// Original 0023E0 -> 01F270, here on an aligned, finite, nonnegative plane.
// All equal maximum candidates therefore have identical raw float bits.
float maximumAbsoluteSpectrum(const float* source, std::int32_t count) noexcept
{
    float maximum = source[0];
    std::int32_t index = 0;
    if (count >= 8) {
#if 0  // Retained SSE maximum reduction.
        __m128 accumulated = _mm_set1_ps(maximum);
        const std::int32_t end = count - (count & 7);
        for (; index < end; index += 8) {
            accumulated = _mm_max_ps(_mm_load_ps(source + index), accumulated);
            accumulated = _mm_max_ps(_mm_load_ps(source + index + 4), accumulated);
        }
        alignas(16) float lanes[4];
        _mm_store_ps(lanes, accumulated);
#endif
        float lanes[4] = {maximum, maximum, maximum, maximum};
        const std::int32_t end = count - (count & 7);
        for (; index < end; index += 8) {
            for (int lane = 0; lane < 4; ++lane) {
                lanes[lane] = detail::MaxFloat32SecondOnTie(source[index + lane], lanes[lane]);
                lanes[lane] = detail::MaxFloat32SecondOnTie(source[index + 4 + lane], lanes[lane]);
            }
        }
        maximum = lanes[0];
        for (std::int32_t lane = 1; lane < 4; ++lane) {
            if (maximum <= lanes[lane])
                maximum = lanes[lane];
        }
    }
    for (; index < count; ++index) {
        if (!(source[index] <= maximum))
            maximum = source[index];
    }
    return maximum;
}

// Original 3FF190's fixed scalar route. It first publishes absolute values,
// reduces their maximum, then normalizes in its original four-value order.
void normalizeSpectrum(const float* source, float* destination,
                       std::int32_t count) noexcept
{
    if (count == 0)
        return;
    absoluteSpectrum(source, destination, count);
    const float maximum = multiply(maximumAbsoluteSpectrum(destination, count),
                                    fromBits(0x3a83126fu));
    const float epsilon = fromBits(0x0da24260u);
    const float multiplier = divide(1.0f, add(maximum, epsilon));
    if (count > 0) {
        const std::int32_t end = ((count - 1) / 4 + 1) * 4;
        for (std::int32_t index = 0; index < end; index += 4) {
            for (std::int32_t lane = 0; lane < 4; ++lane) {
                const std::int32_t current = index + lane;
                float value = source[current];
                if (maximum <= destination[current])
                    value = divide(value, add(destination[current], epsilon));
                else if (lane == 3)
                    value = multiply(multiplier, value);
                else
                    value = multiply(value, multiplier);
                destination[current] = value;
            }
        }
    }
}

// Original 3FF490 scalar fallback used for non-0x20 TNS quality classes.
void normalizeSpectrumHighQualityFallback(
    const float* source, float* destination, std::int32_t count) noexcept
{
    if (count <= 0 || count > 1024)
        return;
    const std::int32_t end = ((count - 1) / 4 + 1) * 4;

    const float alpha = fromBits(0x3e199998u);
    const float beta = fromBits(0x3f59999au);
    const float epsilon = fromBits(0x0da24260u);
    absoluteSpectrum(source, destination, count);
    for (std::int32_t index = count; index < end; ++index)
        destination[index] = 0.0f;

    float state = 0.0f;
    for (std::int32_t index = 0; index < end; ++index) {
        state = add(multiply(destination[index], alpha), multiply(state, beta));
        destination[index] = state;
    }
    for (std::int32_t pass = 0; pass < 2; ++pass) {
        state = 0.0f;
        for (std::int32_t index = end; index-- > 0;) {
            state = add(multiply(state, beta), multiply(destination[index], alpha));
            destination[index] = state;
        }
        state = 0.0f;
        for (std::int32_t index = 0; index < end; ++index) {
            state = add(multiply(destination[index], alpha), multiply(state, beta));
            destination[index] = state;
        }
    }

    // 3FF660..3FF706 keeps the backward filter state separate from the
    // maximum reduction. XMM5 is still zero at the start of this final pass.
    state = 0.0f;
    float maximumEnvelope = -1.0f;
    for (std::int32_t index = end; index-- > 0;) {
        state = add(multiply(state, beta), multiply(destination[index], alpha));
        destination[index] = state;
        if (!(state <= maximumEnvelope))
            maximumEnvelope = state;
    }

    const float scaledMaximum = multiply(maximumEnvelope, fromBits(0x3a83126fu));
    const float multiplier = divide(1.0f, add(scaledMaximum, epsilon));
    for (std::int32_t index = 0; index < end; ++index) {
        float value = source[index];
        if (scaledMaximum <= destination[index])
            value = divide(value, add(destination[index], epsilon));
        else
            value = multiply(value, multiplier);
        destination[index] = value;
    }
}

// Original 3FF100. The reciprocal estimate receives one Newton step; zero
// denominators use the captured 63C710 vector, without the scalar epsilon.
void normalizeSpectrumPackedDivision(const float* source, float* destination,
                                     std::int32_t count, float floor) noexcept
{
#if 0  // Retained hardware reciprocal-estimate and Newton step.
    const __m128 lower = _mm_set1_ps(floor);
    const __m128 one = _mm_set1_ps(fromBits(0x3f800000u));
    const __m128 zeroReplacement = _mm_set1_ps(fromBits(0x7149f2cau));
    for (std::int32_t index = 0; index < count / 4 * 4; index += 4) {
        const __m128 denominator = _mm_max_ps(_mm_loadu_ps(destination + index), lower);
        const __m128 estimate = _mm_rcp_ps(denominator);
        const __m128 zero = _mm_cmpeq_ps(denominator, _mm_setzero_ps());
        const __m128 error = _mm_sub_ps(one, _mm_mul_ps(estimate, denominator));
        const __m128 refined = _mm_add_ps(_mm_mul_ps(error, estimate), estimate);
        const __m128 reciprocal = _mm_or_ps(_mm_andnot_ps(zero, refined),
                                            _mm_and_ps(zero, zeroReplacement));
        _mm_storeu_ps(destination + index,
                     _mm_mul_ps(reciprocal, _mm_loadu_ps(source + index)));
    }
#endif
    if (count < 4)
        return;
    static constexpr auto reciprocalMantissas = [] {
        std::array<std::uint32_t, 2048> result{};
        for (std::uint32_t bucket = 0; bucket < result.size(); ++bucket) {
            // Midpoint = divisor/4096; round its reciprocal to the 1/8192 grid.
            // The odd divisor prevents exact half-grid ties.
            const std::uint32_t divisor = 4097u + 2u * bucket;
            const std::uint32_t rounded = (0x02000000u + divisor / 2u) / divisor;
            result[bucket] = (rounded - 4096u) << 11;
        }
        return result;
    }();
    static_assert(reciprocalMantissas.front() == 0x007ff000u);
    static_assert(reciprocalMantissas.back() == 0x00000800u);
    const auto estimateReciprocal = [](const float value) noexcept {
        const std::uint32_t bits = read<std::uint32_t>(&value, 0);
        const std::uint32_t exponent = (bits >> 23) & 0xffu;
        if ((bits & 0x80000000u) != 0 || exponent == 0 || exponent >= 253u)
            return detail::ReciprocalEstimateFloat32(value);
        return fromBits(reciprocalMantissas[(bits >> 12) & 0x7ffu] |
                        ((253u - exponent) << 23));
    };
    const auto refinedReciprocal = [estimateReciprocal](const float denominator) noexcept {
        const float estimate = estimateReciprocal(denominator);
#if FLT_EVAL_METHOD == 0
        // One observable store also evaluates refinement for zero denominators.
        const float product = estimate * denominator;
        const float error = 1.0f - product;
        const float correction = error * estimate;
        const volatile float refined = correction + estimate;
#else
        const float error = subtract(1.0f, multiply(estimate, denominator));
        const float refined = add(multiply(error, estimate), estimate);
#endif
        return denominator == 0.0f ? fromBits(0x7149f2cau) : refined;
    };
    float floorReciprocal = 0.0f;
    bool haveFloorReciprocal = false;
    for (std::int32_t index = 0; index < count / 4 * 4; index += 4) {
        float output[4];
        for (int lane = 0; lane < 4; ++lane) {
            // All values clamped to the fixed floor share the same refinement.
            float reciprocal;
            if (destination[index + lane] > floor) {
                reciprocal = refinedReciprocal(destination[index + lane]);
            } else {
                if (!haveFloorReciprocal) {
                    floorReciprocal = refinedReciprocal(floor);
                    haveFloorReciprocal = true;
                }
                reciprocal = floorReciprocal;
            }
#if FLT_EVAL_METHOD == 0
            output[lane] = reciprocal * source[index + lane];
#else
            output[lane] = multiply(reciprocal, source[index + lane]);
#endif
        }
        for (int lane = 0; lane < 4; ++lane)
            destination[index + lane] = output[lane];
    }
}

// Original 3FF340's C four-state recurrence. 63C6E0 contains alpha cubed;
// 63C6F0 contains {0,beta,beta,beta}. The backward pass carries the forward
// states and uses the opposite addition order, as in the native C/ASM.
void normalizeSpectrumHighQualityPacked(
    const float* source, float* destination, std::int32_t count) noexcept
{
    const float inputScale = fromBits(0x3b5d2f14u);
    const float beta = fromBits(0x3f59999au);
    float states[4] = {};
    const std::int32_t end = count > 0 ? ((count - 1) / 4 + 1) * 4 : 0;
    for (std::int32_t index = 0; index < end; ++index) {
        float scaled = multiply(source[index], inputScale);
        const std::uint32_t magnitude = read<std::uint32_t>(&scaled, 0) & 0x7fffffffu;
        scaled = fromBits(magnitude);
#if FLT_EVAL_METHOD == 0
        const float product0 = states[0] * 0.0f;
        const float product1 = states[1] * beta;
        const float product2 = states[2] * beta;
        const float product3 = states[3] * beta;
        const float next0 = product0 + scaled;
        const float next1 = product1 + states[0];
        const float next2 = product2 + states[1];
        const float next3 = product3 + states[2];
#else
        const float next0 = add(multiply(states[0], 0.0f), scaled);
        const float next1 = add(multiply(states[1], beta), states[0]);
        const float next2 = add(multiply(states[2], beta), states[1]);
        const float next3 = add(multiply(states[3], beta), states[2]);
#endif
        states[0] = next0;
        states[1] = next1;
        states[2] = next2;
        states[3] = next3;
        destination[index] = next3;
    }
    float maximum = 0.0f;
    for (std::int32_t index = count; index-- > 0;) {
#if FLT_EVAL_METHOD == 0
        // Native 3FF410 adds the prior states before each separately rounded product.
        const float scaled = destination[index] * inputScale;
        const float product0 = states[0] * 0.0f;
        const float product1 = states[1] * beta;
        const float product2 = states[2] * beta;
        const float product3 = states[3] * beta;
        const float next0 = scaled + product0;
        const float next1 = states[0] + product1;
        const float next2 = states[1] + product2;
        const float next3 = states[2] + product3;
#else
        const float scaled = multiply(destination[index], inputScale);
        const float next0 = add(scaled, multiply(states[0], 0.0f));
        const float next1 = add(states[0], multiply(states[1], beta));
        const float next2 = add(states[1], multiply(states[2], beta));
        const float next3 = add(states[2], multiply(states[3], beta));
#endif
        states[0] = next0;
        states[1] = next1;
        states[2] = next2;
        states[3] = next3;
        destination[index] = next3;
        if (!(next3 <= maximum))
            maximum = next3;
    }
    normalizeSpectrumPackedDivision(source, destination, count,
        multiply(maximum, fromBits(0x3a83126fu)));
}

// Original all-unit 3FFC80 -> 002250 -> 012820. Source values in each eight
// element batch are all loaded before the first destination write.
void multiplyUnit(const float* first, const float* second, float* destination,
                  std::int32_t count) noexcept
{
    std::int32_t index = 0;
    const std::uintptr_t address = reinterpret_cast<std::uintptr_t>(destination);
    if (count >= 8 && (address & 3u) == 0u) {
        const std::int32_t prefix = (address & 15u) == 0u ? 0 :
            static_cast<std::int32_t>((16u - (address & 15u)) >> 2);
        if (prefix + 8 <= count) {
            for (; index < prefix; ++index)
                destination[index] = multiply(first[index], second[index]);
            const std::int32_t end = count - ((count - prefix) & 7);
            for (; index < end; index += 8) {
#if 0  // Retained SSE multiply batch.
                const __m128 first0 = _mm_loadu_ps(first + index);
                const __m128 first1 = _mm_loadu_ps(first + index + 4);
                const __m128 second0 = _mm_loadu_ps(second + index);
                const __m128 second1 = _mm_loadu_ps(second + index + 4);
                _mm_storeu_ps(destination + index, _mm_mul_ps(first0, second0));
                _mm_storeu_ps(destination + index + 4, _mm_mul_ps(first1, second1));
#endif
                float results[8];
                for (int lane = 0; lane < 8; ++lane)
                    results[lane] = multiply(first[index + lane], second[index + lane]);
                for (int lane = 0; lane < 8; ++lane)
                    destination[index + lane] = results[lane];
            }
        }
    }
    for (; index < count; ++index)
        destination[index] = multiply(first[index], second[index]);
}

// Original 3FEEC0. The two halves of work are updated with the saved old
// operands in the same order as the scalar/unrolled native recursion.
float reflectionCoefficients(const float* correlations, float* coefficients,
                             std::int32_t order, float* work) noexcept
{
    std::memmove(work, correlations, static_cast<std::size_t>(order) * 4);
    std::memmove(work + order, correlations + 1,
                 static_cast<std::size_t>(order) * 4);
    for (std::int32_t index = 0; index < order; ++index) {
        const float coefficient = work[0] == 0.0f ? 0.0f :
            negateBits(divide(work[order + index], work[0]));
        coefficients[index] = coefficient;
        for (std::int32_t item = 0; item < order - index; ++item) {
            const float backward = work[order + index + item];
            const float forward = work[item];
            work[item] = add(multiply(backward, coefficient), forward);
            work[order + index + item] = add(multiply(forward, coefficient), backward);
        }
    }
    const float epsilon = fromBits(0x0da24260u);
    return divide(add(correlations[0], epsilon), add(work[0], epsilon));
}

// Original 3FE8F0's two scalar FIR directions. Direction zero delays writes by
// order samples, keeping the original source history available during in-place
// filtering. The other direction reads future input and pads only its tail.
void filterSamples(const float* source, std::int32_t count,
                   const float* coefficients, std::int32_t order,
                   float* destination, std::int32_t direction) noexcept
{
    const auto addProduct = [](float total, float sample, float coefficient) noexcept {
#if FLT_EVAL_METHOD == 0
        const float product = sample * coefficient;
        return total + product;
#else
        return add(total, multiply(sample, coefficient));
#endif
    };
    float temporary[48];
    if (direction == 0) {
        const std::int32_t firstCount = order < count ? order : count;
        std::memset(temporary, 0, static_cast<std::size_t>(order) * 4);
        std::memmove(temporary + order, source,
                     static_cast<std::size_t>(firstCount) * 4);
        for (std::int32_t index = 0; index < firstCount; ++index) {
            float value = temporary[order + index];
            for (std::int32_t coefficient = 0; coefficient < order; ++coefficient)
                value = addProduct(value, temporary[index + order - 1 - coefficient],
                                   coefficients[coefficient]);
            temporary[index] = value;
        }
        const std::int32_t remaining = count - firstCount;
        std::int32_t slot = 0;
        for (std::int32_t index = 0; index < remaining; ++index) {
            float value = source[index + order];
            for (std::int32_t coefficient = 0; coefficient < order; ++coefficient)
                value = addProduct(value, source[index + order - 1 - coefficient],
                                   coefficients[coefficient]);
            destination[index] = temporary[slot];
            temporary[slot] = value;
            ++slot;
            if (slot >= firstCount)
                slot = 0;
        }
        for (std::int32_t index = 0; index < firstCount; ++index) {
            destination[remaining + index] = temporary[slot];
            ++slot;
            if (slot >= firstCount)
                slot = 0;
        }
    } else {
        const std::int32_t firstCount = count - order > 0 ? count - order : 0;
        for (std::int32_t index = 0; index < firstCount; ++index) {
            float value = source[index];
            for (std::int32_t coefficient = 0; coefficient < order; ++coefficient)
                value = addProduct(value, source[index + coefficient + 1],
                                   coefficients[coefficient]);
            destination[index] = value;
        }
        std::memmove(temporary, source + firstCount,
                     static_cast<std::size_t>(order) * 4);
        std::memset(temporary + order, 0, static_cast<std::size_t>(order) * 4);
        for (std::int32_t index = firstCount; index < count; ++index) {
            const std::int32_t temporaryIndex = index - firstCount;
            float value = temporary[temporaryIndex];
            for (std::int32_t coefficient = 0; coefficient < order; ++coefficient)
                value = addProduct(value, temporary[temporaryIndex + coefficient + 1],
                                   coefficients[coefficient]);
            destination[index] = value;
        }
    }
}

// Original 3FF800: quantize and reconstruct reflection coefficients, shorten
// the actual order, convert to the polynomial, then apply the two native passes.
void quantizeAndFilter(float* samples, std::int32_t bandLimit,
                       const std::uint16_t* boundaries, float* coefficients,
                       std::int32_t order, std::int32_t resolution,
                       void* filterRecord, float* polynomial) noexcept
{
    const std::int32_t firstBand = read<std::int32_t>(filterRecord, 0);
    const std::uint32_t firstLine = boundaries[firstBand];
    std::int32_t lastBand = read<std::int32_t>(filterRecord, 4);
    if (bandLimit <= lastBand)
        lastBand = bandLimit;
    const std::int32_t count = static_cast<std::int32_t>(boundaries[lastBand]) -
                               static_cast<std::int32_t>(firstLine);
    for (std::int32_t index = 0; index < order; ++index) {
        const float coefficient = coefficients[index];
        const double angle = EvaluateTnsFiniteAsinSelectorZero(static_cast<double>(coefficient));
        float value = multiply(fromDouble(angle),
            quantizationScale(resolution, coefficient < 0.0f, false));
        if (value <= 0.0f)
            value = subtract(value, fromBits(0x3f000000u));
        else
            value = add(value, fromBits(0x3f000000u));
        // const std::int32_t code = _mm_cvttss_si32(_mm_set_ss(value));
        const std::int32_t code = detail::TruncateFloatToInt32(value);
        write(filterRecord, 0x14 + static_cast<std::int64_t>(index) * 2,
               static_cast<std::uint16_t>(static_cast<std::uint32_t>(code)));
    }
    for (std::int32_t index = 0; index < order; ++index) {
        const std::int16_t code = read<std::int16_t>(filterRecord,
            0x14 + static_cast<std::int64_t>(index) * 2);
        const float value = multiply(fromInt(code),
            quantizationScale(resolution, code < 0, true));
        coefficients[index] = fromDouble(EvaluateTnsReducedSineSelectorZero(
            static_cast<double>(value)));
    }
    std::int32_t last = order - 1;
    while (last >= 0) {
        const float value = coefficients[last];
        if (fromBits(0x3dcccccdu) < value || value < fromBits(0xbdcccccdu))
            break;
        --last;
    }
    const std::int32_t effectiveOrder = last + 1;
    polynomial[0] = coefficients[0];
    float reversed[16];
    for (std::int32_t index = 1; index < effectiveOrder; ++index) {
        for (std::int32_t item = 0; item < index; ++item)
            reversed[item] = polynomial[index - item - 1];
        for (std::int32_t item = 0; item < index; ++item)
            polynomial[item] = add(multiply(reversed[item], coefficients[index]),
                                   polynomial[item]);
        polynomial[index] = coefficients[index];
    }
    const std::int32_t direction = read<std::int32_t>(filterRecord, 0xc);
    if (direction == 0) {
        float forwardPolynomial[17];
        std::memmove(forwardPolynomial + 1, polynomial,
                     static_cast<std::size_t>(effectiveOrder) * 4);
        forwardPolynomial[0] = 1.0f;
        ApplyTnsForwardFilterForSelector(samples + firstLine, count,
                                   forwardPolynomial, effectiveOrder + 1,
                                    NativeAnalysisBackendSelector());
    }
    filterSamples(samples + firstLine, count, polynomial, effectiveOrder,
                   samples + firstLine, direction);
    write(filterRecord, 8, effectiveOrder);
}

void filterWindow(float* samples, void* window, void* filterRecord) noexcept
{
    quantizeAndFilter(samples, read<std::int32_t>(window, 0x74),
        read<const std::uint16_t*>(window, 0x78), floats(window, 0x80),
        read<std::int32_t>(window, 0x70), read<std::int32_t>(window, 8),
        filterRecord, floats(window, 0xb0));
}

struct WindowEnergy {
    float filtered;
    float saved;
};

WindowEnergy measureWindow(float* samples, const float* savedSamples,
                            const std::uint16_t* boundaries,
                            std::int32_t firstBand, std::int32_t lastLine) noexcept
{
    const std::int32_t firstLine = boundaries[firstBand];
    if (firstLine < lastLine) {
        const std::int32_t count = lastLine - firstLine;
        return {dotNativeBackend(samples + firstLine, samples + firstLine, count),
                dotNativeBackend(savedSamples + firstLine, savedSamples + firstLine, count)};
    }
    return {fromBits(0x42c80000u), 1.0f};
}

bool rejectsWindow(WindowEnergy energy, float energyGate, float metricScale,
                    float metric) noexcept
{
    return energy.saved < multiply(energy.filtered, energyGate) ||
           multiply(energy.saved, metricScale) < multiply(energy.filtered, metric);
}

}  // namespace

void AnalyzeTnsChannel(
    void* nativeTns, const float* samples, const void* plan,
    std::int32_t sequence, std::int32_t coefficientResolution,
    std::int32_t frameLength, std::int32_t processingMode,
    std::int32_t cpuSelector) noexcept
{
    const void* const descriptor = read<const void*>(plan, 0);
    const std::uint16_t bandCount = read<std::uint16_t>(descriptor, 2);
    const auto* const boundaries = static_cast<const std::uint16_t*>(at(descriptor, 0x6e));
    const void* const parameters = read<const void*>(nativeTns, sequence == 2 ? 0x718 : 0x710);
    const float* const weights = floats(nativeTns, sequence == 2 ? 0x75c : 0x728);
    write(nativeTns, 0xc, std::int32_t{sequence == 2 ? 8 : 1});
    write(nativeTns, 0, std::uint8_t{0});
    for (std::int32_t index = 0; index < read<std::int32_t>(nativeTns, 0xc); ++index)
        write(nativeTns, 0x14 + static_cast<std::int64_t>(index) * 0xe0, std::int32_t{0});
    const std::int32_t order = read<std::int32_t>(parameters, 0);
    std::int32_t sampleOffset = 0;
    for (std::int32_t index = 0; index < read<std::int32_t>(nativeTns, 0xc); ++index) {
        void* const window = at(nativeTns, 0x10 + static_cast<std::int64_t>(index) * 0xe0);
        write(window, 0x70, order);
        write(window, 0x78, boundaries);
        write(window, 0x6c, static_cast<std::int32_t>(bandCount));
        // Native 4005B0's RSP+120 buffer is 16 modulo 32 on this call path;
        // backend-six dot products use that offset to select their scalar prefix.
        alignas(32) float normalizedStorage[1024 + 4];
        float* const normalized = normalizedStorage + 4;
        const float* const windowSamples =
            samples + (sequence == 2 ? sampleOffset / 8 : 0);
        const std::int32_t normalizationCount = boundaries[bandCount];
        if (processingMode == 0x20) {
            if (cpuSelector > 0) {
                absoluteSpectrum(windowSamples, normalized, normalizationCount);
                const float floor = multiply(
                    maximumAbsoluteSpectrum(normalized, normalizationCount),
                    fromBits(0x3a83126fu));
                normalizeSpectrumPackedDivision(windowSamples, normalized,
                                                 normalizationCount, floor);
            } else {
                normalizeSpectrum(windowSamples, normalized, normalizationCount);
            }
        } else if (cpuSelector > 0) {
            normalizeSpectrumHighQualityPacked(windowSamples, normalized, normalizationCount);
        } else {
            normalizeSpectrumHighQualityFallback(windowSamples, normalized, normalizationCount);
        }
        const std::int32_t firstLine = boundaries[read<std::int32_t>(parameters, 0x1c)];
        const std::int32_t lastLine = boundaries[read<std::int32_t>(parameters, 0x20)];
        alignas(16) float correlations[13] = {};
        float work[24] = {};
        for (std::int32_t lag = 0; lag < add32(order, 1); ++lag)
            correlations[lag] = dotNativeBackend(normalized + firstLine,
                normalized + firstLine + lag, lastLine - firstLine - lag);
        multiplyUnit(correlations, weights, correlations, add32(order, 1));
        const float metric = reflectionCoefficients(correlations, floats(window, 0x80), order, work);
        write(window, 0, metric);
        std::int32_t resolution = coefficientResolution;
        if (coefficientResolution < 3)
            resolution = sequence == 2 || read<float>(parameters, 8) < metric ? 4 : 3;
        sampleOffset = add32(sampleOffset, frameLength);
        write(window, 8, resolution);
    }
}

void AnalyzeTnsChannelSelectorZero(
    void* nativeTns, const float* samples, const void* plan,
    std::int32_t sequence, std::int32_t coefficientResolution,
    std::int32_t frameLength, std::int32_t processingMode) noexcept
{
    AnalyzeTnsChannel(nativeTns, samples, plan, sequence, coefficientResolution,
                      frameLength, processingMode, 0);
}

void ProcessTnsChannelSelectorZero(
    void* nativeTns, const void* pairedTns, std::uint8_t saveSamples,
    std::int32_t control, std::uint8_t* rawFlag,
    float* samples, float* savedSamples, const void* plan,
    std::int32_t sequence, std::int32_t frameLength,
    const void* modelParameters) noexcept
{
    (void)rawFlag;
    write(nativeTns, 0, std::uint8_t{0});
    for (std::int32_t index = 0; index < read<std::int32_t>(nativeTns, 0xc); ++index)
        write(nativeTns, 0x14 + static_cast<std::int64_t>(index) * 0xe0, std::int32_t{0});
    const bool shortWindow = sequence == 2;
    const void* const parameters = read<const void*>(nativeTns, shortWindow ? 0x718 : 0x710);
    const std::uint32_t cap = read<std::uint32_t>(nativeTns, shortWindow ? 8 : 4);
    const float energyGate = shortWindow ? shortEnergyGate() : fromBits(0x3fb33333u);
    const float metricScale = shortWindow ? 1.0f : fromBits(0x3f99999au);
    write(nativeTns, 0xc, std::int32_t{shortWindow ? 8 : 1});
    if (read<std::uint8_t>(parameters, 0x44) != 0)
        return;
    const void* const descriptor = read<const void*>(plan, 0);
    const auto* const boundaries = static_cast<const std::uint16_t*>(at(descriptor, 0x6e));
    const std::int32_t bandCount = read<std::uint16_t>(descriptor, 2);
    const std::int32_t lastLineLimit = read<std::int32_t>(plan, 0xc) - 1;
    const std::int32_t fallbackBand = read<std::int32_t>(parameters, 0x1c);
    const std::int32_t firstBand = read<std::int32_t>(parameters, 0x24);
    const void* const descriptorFlags = read<const void*>(nativeTns, 0x720);
    const std::int32_t direction = read<std::uint16_t>(descriptorFlags, 0);
    const std::int32_t bandLimit = cap == 0xffffffffu ? bandCount : signedBits(cap);
    const std::size_t frameBytes = static_cast<std::size_t>(frameLength) * 4;
    std::int32_t scan = 1;
    while (static_cast<std::int32_t>(boundaries[scan]) <= lastLineLimit)
        ++scan;
    std::int32_t runningOffset = 0;
    for (std::int32_t index = 0; index < read<std::int32_t>(nativeTns, 0xc); ++index) {
        const std::int64_t rowOffset = static_cast<std::int64_t>(index) * 0xe0;
        void* const window = at(nativeTns, 0x10 + rowOffset);
        void* const record = at(window, 0xc);
        float* const outputWeights = floats(nativeTns,
            0x790 + static_cast<std::int64_t>(index) * 0x1cc);
        for (std::int32_t item = 0; item < 115; ++item)
            outputWeights[item] = 1.0f;
        const void* const pairedWindow = pairedTns == nullptr ? nullptr : at(pairedTns, 0x10 + rowOffset);
        const std::int32_t sampleOffset = runningOffset / 8;
        write(window, 0x6c, bandCount);
        write(window, 0x74, bandLimit);
        write(window, 0x78, boundaries);
        alignas(16) float localSaved[1024];
        float* const selectedSaved = saveSamples != 0 ? savedSamples : localSaved;
        if (saveSamples != 0)
            std::memmove(selectedSaved, samples, frameBytes);
        float* const windowSaved = selectedSaved + (shortWindow ? sampleOffset : 0);
        float* const windowSamples = samples + (shortWindow ? sampleOffset : 0);
        const auto saveLocalWindow = [&]() noexcept {
            if (saveSamples == 0)
                std::memmove(windowSaved, windowSamples,
                             shortWindow ? frameBytes >> 3 : frameBytes);
        };
        const float metric = read<float>(window, 0);
        float factor = fromBits(0x40c00000u);
        bool selected = false;
        std::int32_t selectedFirstLine = 0;
        if (control != 2) {
            if (read<float>(parameters, 4) <= metric) {
                write(record, 0, firstBand);
                write(record, 4, bandCount);
                write(record, 0xc, direction);
                write(record, 0x10, metric);
                write(window, 4, std::int32_t{1});
                saveLocalWindow();
                filterWindow(windowSamples, window, record);
                std::int32_t lastBand = read<std::int32_t>(record, 4);
                if (bandLimit <= lastBand)
                    lastBand = bandLimit;
                std::int32_t lastLine = boundaries[lastBand];
                if (lastLineLimit < lastLine)
                    lastLine = lastLineLimit;
                std::int32_t activeFirstBand = read<std::int32_t>(record, 0);
                selectedFirstLine = boundaries[activeFirstBand];
                WindowEnergy energy = measureWindow(windowSamples, windowSaved,
                    boundaries, activeFirstBand, lastLine);
                if (rejectsWindow(energy, energyGate, metricScale, metric)) {
                    if (activeFirstBand < fallbackBand) {
                        std::memmove(windowSamples, windowSaved,
                                     shortWindow ? frameBytes >> 3 : frameBytes);
                        write(record, 0, fallbackBand);
                        filterWindow(windowSamples, window, record);
                        activeFirstBand = fallbackBand;
                        selectedFirstLine = boundaries[fallbackBand];
                        energy = measureWindow(windowSamples, windowSaved,
                            boundaries, activeFirstBand, lastLine);
                    }
                    if (rejectsWindow(energy, energyGate, metricScale, metric)) {
                        std::memmove(windowSamples, windowSaved,
                                     shortWindow ? frameBytes >> 3 : frameBytes);
                        write(window, 4, std::int32_t{0});
                    } else {
                        selected = true;
                    }
                } else {
                    selected = true;
                }
                if (selected) {
                    const float ratio = divide(energy.saved, energy.filtered);
                    if (ratio <= factor)
                        factor = ratio;
                }
            }
        } else if (read<std::uint8_t>(pairedTns, 0) != 0 &&
                   read<std::int32_t>(pairedWindow, 4) != 0) {
            write(record, 0, read<std::int32_t>(pairedWindow, 0xc));
            write(record, 4, read<std::int32_t>(pairedWindow, 0x10));
            write(record, 0xc, direction);
            write(record, 0x10, metric);
            write(window, 4, std::int32_t{1});
            saveLocalWindow();
            filterWindow(windowSamples, window, record);
            std::int32_t lastBand = read<std::int32_t>(record, 4);
            if (bandLimit <= lastBand)
                lastBand = bandLimit;
            std::int32_t lastLine = boundaries[lastBand];
            if (lastLineLimit < lastLine)
                lastLine = lastLineLimit;
            const std::int32_t activeFirstBand = read<std::int32_t>(record, 0);
            selectedFirstLine = boundaries[activeFirstBand];
            const WindowEnergy energy = measureWindow(windowSamples, windowSaved,
                boundaries, activeFirstBand, lastLine);
            const float ratio = divide(energy.saved, energy.filtered);
            if (ratio <= factor)
                factor = ratio;
            selected = true;
        }
        if (selected) {
            write(nativeTns, 0, std::uint8_t{1});
            write(record, 0x10, factor);
            const auto* partitions = read<const std::int32_t*>(modelParameters, 0x18);
            std::int32_t partition = 0;
            while (partitions[partition] < selectedFirstLine)
                ++partition;
            if (read<std::int32_t>(window, 4) > 0 &&
                (read<std::uint8_t>(descriptorFlags, 2) & 2u) != 0u) {
                const std::int32_t begin = read<std::int32_t>(parameters, 0x40);
                if (partition <= begin)
                    partition = begin;
                const std::int32_t end = read<std::int32_t>(parameters, 0x3c);
                for (; partition < end; ++partition) {
                    const std::int32_t filterCount = read<std::int32_t>(window, 4);
                    if (fromBits(0x40800000u) <=
                        read<float>(window, static_cast<std::int64_t>(filterCount) * 0x30 - 0x14))
                        write(outputWeights, static_cast<std::int64_t>(partition) * 4,
                               std::uint32_t{0x3fd5c28f});
                }
            }
        }
        runningOffset = add32(runningOffset, frameLength);
    }
}

void ApplyTnsToAnalysisPlanesSelectorZero(
    void* nativeChannel, void* nativeTns, std::int32_t sequence) noexcept
{
    for (std::int32_t index = 0; index < read<std::int32_t>(nativeTns, 0xc); ++index) {
        void* const window = at(nativeTns, 0x10 + static_cast<std::int64_t>(index) * 0xe0);
        const std::int32_t filterCount = read<std::int32_t>(window, 4);
        if (filterCount > 0) {
            const std::int64_t pointerOffset = sequence == 2 ? 0x158 + index * 0x10 : 0x148;
            float* const first = read<float*>(nativeChannel, pointerOffset);
            float* const second = read<float*>(nativeChannel, pointerOffset + 8);
            void* const record = at(window, 0xc + static_cast<std::int64_t>(filterCount - 1) * 0x30);
            filterWindow(first, window, record);
            if (second != first)
                filterWindow(second, window, record);
        }
    }
}

}  // namespace catb::aac::recovered
