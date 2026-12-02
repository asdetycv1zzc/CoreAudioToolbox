#include "pam_quantization.h"
#include "detail/portable_numeric.h"

#include <cfloat>
#include <cstdint>
#include <cstring>
// #include <immintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {

static_assert(sizeof(unsigned int) == 4);
static_assert(sizeof(int) == 4);
static_assert(sizeof(long long) == 8);
static_assert(sizeof(void*) == 8);

namespace {

template <typename Bindings>
int buildMagnitudeSignProducts(
    const float* source,
    float* magnitudes,
    unsigned char* signs,
    float* products,
    int count,
    const Bindings& bindings)
{
    if (count <= 0)
        return count;

    std::uint64_t magnitudeMaskBits;
    static_assert(sizeof(magnitudeMaskBits) == sizeof(bindings.magnitudeMaskBits));
    std::memcpy(&magnitudeMaskBits, &bindings.magnitudeMaskBits,
                sizeof(magnitudeMaskBits));
    const auto transform = bindings.scalarTransform;
    const unsigned long long length = static_cast<unsigned int>(count);
    for (unsigned long long index = 0; index < length; ++index) {
        const float input = source[index];
        const double widenedInput = static_cast<double>(input);
        std::uint64_t inputBits;
        std::memcpy(&inputBits, &widenedInput, sizeof(inputBits));
        const double masked = [&]() noexcept {
            const std::uint64_t bits = inputBits & magnitudeMaskBits;
            double value;
            std::memcpy(&value, &bits, sizeof(value));
            return value;
        }();
        const float magnitude = static_cast<float>(masked);
        magnitudes[index] = magnitude;

        if (input < 0.0f)
            signs[index] = 0xff;
        else
            signs[index] = input == 0.0f ? 0 : 1;

        const double firstValue = transform(static_cast<double>(magnitude));
        const float first = static_cast<float>(firstValue);
        const double secondValue = transform(static_cast<double>(first));
        const float second = static_cast<float>(secondValue);
        products[index] = detail::MultiplyFloat32(second, first);
    }
    return count;
}

// 41A690: all operations are binary32 and separate. In particular the fourth
// power is (y*y)*(y*y), and y*quarter is rounded before the correction multiply.
#if 0  // Retained SSE2 reciprocal-root refinement and sign packing.
__m128 packedMagnitudeProduct(const __m128 magnitude)
{
    const __m128 minimumNormal = _mm_castsi128_ps(_mm_set1_epi32(0x00800000));
    const __m128 negativeOne = _mm_castsi128_ps(_mm_set1_epi32(0xbf800000u));
    const __m128 quarter = _mm_castsi128_ps(_mm_set1_epi32(0x3e800000));
    const __m128 biasedMagnitude = _mm_add_ps(magnitude, minimumNormal);
    const __m128 root = _mm_rsqrt_ps(_mm_rsqrt_ps(biasedMagnitude));
    const __m128 reciprocal = _mm_rcp_ps(biasedMagnitude);
    const __m128 rootSquared = _mm_mul_ps(root, root);
    const __m128 rootFourth = _mm_mul_ps(rootSquared, rootSquared);
    const __m128 reciprocalError = _mm_add_ps(
        _mm_mul_ps(reciprocal, magnitude), negativeOne);
    const __m128 refinedReciprocal = _mm_sub_ps(
        reciprocal, _mm_mul_ps(reciprocalError, reciprocal));
    const __m128 rootError = _mm_add_ps(
        _mm_mul_ps(refinedReciprocal, rootFourth), negativeOne);
    const __m128 correctedRoot = _mm_sub_ps(
        root, _mm_mul_ps(rootError, _mm_mul_ps(root, quarter)));
    return _mm_mul_ps(_mm_mul_ps(correctedRoot, correctedRoot), correctedRoot);
}

__m128i packedMagnitudeSigns(const __m128 input)
{
    const __m128 zero = _mm_setzero_ps();
    return _mm_add_epi32(
        _mm_add_epi32(_mm_castps_si128(_mm_cmple_ps(input, zero)),
                      _mm_castps_si128(_mm_cmplt_ps(input, zero))),
        _mm_set1_epi32(1));
}
#endif

float packedMagnitudeProduct(const float magnitude) noexcept
{
    const float biasedMagnitude = detail::AddFloat32(magnitude, 0x1.0p-126f);
    const float root = detail::ReciprocalSquareRootEstimateFloat32(
        detail::ReciprocalSquareRootEstimateFloat32(biasedMagnitude));
    const float reciprocal = detail::ReciprocalEstimateFloat32(biasedMagnitude);
    const float rootSquared = detail::MultiplyFloat32(root, root);
    const float rootFourth = detail::MultiplyFloat32(rootSquared, rootSquared);
    const float reciprocalError = detail::AddFloat32(
        detail::MultiplyFloat32(reciprocal, magnitude), -1.0f);
    const float refinedReciprocal = detail::SubtractFloat32(
        reciprocal, detail::MultiplyFloat32(reciprocalError, reciprocal));
    const float rootError = detail::AddFloat32(
        detail::MultiplyFloat32(refinedReciprocal, rootFourth), -1.0f);
    const float rootQuarter = detail::MultiplyFloat32(root, 0.25f);
    const float correctedRoot = detail::SubtractFloat32(
        root, detail::MultiplyFloat32(rootError, rootQuarter));
    return detail::MultiplyFloat32(
        detail::MultiplyFloat32(correctedRoot, correctedRoot), correctedRoot);
}

int packedMagnitudeSigns(const float input) noexcept
{
    if (input < 0.0f)
        return -1;
    return input <= 0.0f ? 0 : 1;
}

}  // namespace

#if 0  // Retained packed SSE2 lane loading, sign packing, and stores.
int BuildPamMagnitudeSignProductsPacked(
    const float* source, float* magnitudes, unsigned char* signs,
    float* products, int count)
{
    const __m128 magnitudeMask = _mm_castsi128_ps(_mm_set1_epi32(0x7fffffff));
    const __m128i byteMask = _mm_set1_epi32(0x00ff00ff);
    for (std::int64_t start = 0; start < count; start += 16) {
        int offsets[4] = {0, 4, 8, 12};
        const std::int64_t remaining = count - start;
        if (remaining < 16) {
            const int lastGroup = static_cast<int>((remaining - 1) / 4) * 4;
            for (int group = 1; group < 4; ++group) {
                if (offsets[group] > lastGroup)
                    offsets[group] = lastGroup;
            }
        }
        __m128 inputs[4];
        __m128 absolute[4];
        __m128i signWords[4];
        for (int group = 0; group < 4; ++group) {
            inputs[group] = _mm_loadu_ps(source + start + offsets[group]);
            signWords[group] = packedMagnitudeSigns(inputs[group]);
            absolute[group] = _mm_and_ps(inputs[group], magnitudeMask);
        }
        const __m128i firstSigns = _mm_and_si128(
            _mm_packs_epi32(signWords[0], signWords[1]), byteMask);
        const __m128i secondSigns = _mm_and_si128(
            _mm_packs_epi32(signWords[2], signWords[3]), byteMask);
        _mm_storeu_si128(reinterpret_cast<__m128i*>(signs + start),
                         _mm_packus_epi16(firstSigns, secondSigns));
        for (int group = 0; group < 4; ++group)
            _mm_storeu_ps(magnitudes + start + offsets[group], absolute[group]);
        __m128 results[4];
        for (int group = 0; group < 4; ++group)
            results[group] = packedMagnitudeProduct(absolute[group]);
        for (int group = 0; group < 4; ++group)
            _mm_storeu_ps(products + start + offsets[group], results[group]);
    }
    return count;
}
#endif

int BuildPamMagnitudeSignProductsPacked(
    const float* source, float* magnitudes, unsigned char* signs,
    float* products, int count)
{
    for (std::int64_t start = 0; start < count; start += 16) {
        int offsets[4] = {0, 4, 8, 12};
        const std::int64_t remaining = count - start;
        if (remaining < 16) {
            const int lastGroup = static_cast<int>((remaining - 1) / 4) * 4;
            for (int group = 1; group < 4; ++group) {
                if (offsets[group] > lastGroup)
                    offsets[group] = lastGroup;
            }
        }
        float inputs[4][4];
        float absolute[4][4];
        float results[4][4];
        unsigned char packedSigns[16];
        for (int group = 0; group < 4; ++group) {
            for (int lane = 0; lane < 4; ++lane)
                inputs[group][lane] = source[start + offsets[group] + lane];
        }
        for (int group = 0; group < 4; ++group) {
            for (int lane = 0; lane < 4; ++lane) {
                const float input = inputs[group][lane];
                std::uint32_t bits;
                std::memcpy(&bits, &input, sizeof(bits));
                bits &= 0x7fffffffu;
                std::memcpy(&absolute[group][lane], &bits, sizeof(bits));
                const int sign = packedMagnitudeSigns(input);
                packedSigns[group * 4 + lane] = sign < 0 ? 0xffu
                    : static_cast<unsigned char>(sign);
            }
        }
        std::memcpy(signs + start, packedSigns, sizeof(packedSigns));
        for (int group = 0; group < 4; ++group) {
            for (int lane = 0; lane < 4; ++lane)
                magnitudes[start + offsets[group] + lane] = absolute[group][lane];
        }
        for (int group = 0; group < 4; ++group) {
            for (int lane = 0; lane < 4; ++lane)
                results[group][lane] = packedMagnitudeProduct(absolute[group][lane]);
        }
        for (int group = 0; group < 4; ++group) {
            for (int lane = 0; lane < 4; ++lane)
                products[start + offsets[group] + lane] = results[group][lane];
        }
    }
    return count;
}

int BuildPamMagnitudeSignProducts(
    const float* source,
    float* magnitudes,
    unsigned char* signs,
    float* products,
    int count,
    const PamMagnitudeSignBindings& bindings)
{
    return buildMagnitudeSignProducts(source, magnitudes, signs, products, count, bindings);
}

int BuildPamMagnitudeSignProducts(
    const float* source,
    float* magnitudes,
    unsigned char* signs,
    float* products,
    int count,
    const SqrtErrorBindings& bindings)
{
    const auto transform = [&bindings](double value) {
        return SqrtWithErrorHandling(value, bindings);
    };
    const struct {
        std::uint64_t magnitudeMaskBits;
        decltype(transform) scalarTransform;
    } nativeBindings{0x7FFFFFFFFFFFFFFFULL, transform};
    return buildMagnitudeSignProducts(
        source, magnitudes, signs, products, count, nativeBindings);
}

void DispatchPamScaledBlock(
    int scaleValue,
    unsigned int count,
    void* firstBuffer,
    void* secondBuffer,
    const PamScaledBlockBindings& bindings)
{
    unsigned int productBits;
    const float* fractionTable;
    const float* quotientTable;
    if (scaleValue < 0) {
        productBits = static_cast<unsigned int>(scaleValue) * 0xfffffffdu;
        fractionTable = bindings.negativeFraction;
        quotientTable = bindings.negativeQuotient;
    } else {
        productBits = static_cast<unsigned int>(scaleValue) * 3u;
        fractionTable = bindings.positiveFraction;
        quotientTable = bindings.positiveQuotient;
    }

    const long long signedProduct = (productBits & 0x80000000u) != 0
        ? static_cast<long long>(productBits) - 0x100000000LL
        : static_cast<long long>(productBits);
    const unsigned int fractionIndex = productBits & 0xfu;
    const long long quotientIndex = signedProduct >= 0
        ? signedProduct / 16 : -1 - ((-1 - signedProduct) / 16);
    const float factor = detail::MultiplyFloat32(
        fractionTable[fractionIndex], quotientTable[quotientIndex]);

    int mode = *bindings.mode;
    if (mode == -1)
        mode = bindings.queryMode();

    const bool usePackedKernel = mode >= 100 &&
        ((reinterpret_cast<std::uintptr_t>(firstBuffer) |
          reinterpret_cast<std::uintptr_t>(secondBuffer)) & 0xfu) == 0 &&
        count >= 20u;
    const float bias = bindings.bias;
    const int signedCount = count <= 0x7fffffffu
        ? static_cast<int>(count) : -1 - static_cast<int>(~count);
    const float* const source = static_cast<const float*>(firstBuffer);
    unsigned int* const destination = static_cast<unsigned int*>(secondBuffer);
    if (usePackedKernel)
        ConvertPamScaledValuesPacked(bias, factor, source, destination, signedCount);
    else
        ConvertPamScaledValues(bias, factor, source, destination, signedCount);
}

#if 0  // Retained scalar-SSE odd/even prefix and four-lane conversion path.
void ConvertPamScaledValues(
    float bias,
    float multiplier,
    const float* source,
    unsigned int* destination,
    int count)
{
    unsigned int index = 0;
    const __m128 multiplierLane = _mm_set_ss(multiplier);
    const __m128 biasLane = _mm_set_ss(bias);

    if ((static_cast<unsigned int>(count) & 1u) != 0) {
        __m128 value = _mm_mul_ss(multiplierLane, _mm_load_ss(source));
        value = _mm_add_ss(value, biasLane);
        const unsigned int lowWord =
            static_cast<unsigned int>(_mm_cvttss_si32(value)) & 0xffffu;
        _mm_storeu_si32(destination, _mm_cvtsi32_si128(static_cast<int>(lowWord)));
        index = 1;
    }

    if ((static_cast<unsigned int>(count) & 2u) != 0) {
        const unsigned int base = index;
        __m128 nextValue = _mm_mul_ss(multiplierLane, _mm_load_ss(source + base + 1));
        nextValue = _mm_add_ss(nextValue, biasLane);
        const unsigned int nextLowWord =
            static_cast<unsigned int>(_mm_cvttss_si32(nextValue)) & 0xffffu;
        __m128 firstValue = _mm_mul_ss(multiplierLane, _mm_load_ss(source + base));
        firstValue = _mm_add_ss(firstValue, biasLane);
        const unsigned int firstLowWord =
            static_cast<unsigned int>(_mm_cvttss_si32(firstValue)) & 0xffffu;
        _mm_storeu_si32(destination + base + 1,
                       _mm_cvtsi32_si128(static_cast<int>(nextLowWord)));
        _mm_storeu_si32(destination + base,
                       _mm_cvtsi32_si128(static_cast<int>(firstLowWord)));
        index += 2;
    }

    const long long signedCount = count;
    if (static_cast<long long>(index) >= signedCount)
        return;

    unsigned long long blocks = static_cast<unsigned long long>(
        (signedCount - static_cast<long long>(index) - 1) / 4 + 1);
    unsigned long long position = index;
    do {
        __m128 value0 = _mm_mul_ss(multiplierLane, _mm_load_ss(source + position));
        __m128 value1 = _mm_mul_ss(multiplierLane, _mm_load_ss(source + position + 1));
        __m128 value2 = _mm_mul_ss(multiplierLane, _mm_load_ss(source + position + 2));
        value0 = _mm_add_ss(value0, biasLane);
        __m128 value3 = _mm_mul_ss(multiplierLane, _mm_load_ss(source + position + 3));
        value1 = _mm_add_ss(value1, biasLane);
        value2 = _mm_add_ss(value2, biasLane);
        const long long result0 = _mm_cvttss_si64(value0);
        value3 = _mm_add_ss(value3, biasLane);
        _mm_storeu_si32(destination + position, _mm_cvtsi64_si128(result0));
        const long long result1 = _mm_cvttss_si64(value1);
        _mm_storeu_si32(destination + position + 1, _mm_cvtsi64_si128(result1));
        const long long result2 = _mm_cvttss_si64(value2);
        _mm_storeu_si32(destination + position + 2, _mm_cvtsi64_si128(result2));
        const long long result3 = _mm_cvttss_si64(value3);
        _mm_storeu_si32(destination + position + 3, _mm_cvtsi64_si128(result3));
        position += 4;
    } while (--blocks != 0);
}
#endif

void ConvertPamScaledValues(
    float bias,
    float multiplier,
    const float* source,
    unsigned int* destination,
    int count)
{
    unsigned int index = 0;
    const auto convertLowWord = [multiplier, bias](const float input) noexcept {
        const float scaled = detail::MultiplyFloat32(multiplier, input);
        const float biased = detail::AddFloat32(scaled, bias);
        return static_cast<unsigned int>(
            detail::TruncateFloatToInt32(biased)) & 0xffffu;
    };

    if ((static_cast<unsigned int>(count) & 1u) != 0) {
        destination[0] = convertLowWord(source[0]);
        index = 1;
    }

    if ((static_cast<unsigned int>(count) & 2u) != 0) {
        const unsigned int base = index;
        const unsigned int nextLowWord = convertLowWord(source[base + 1]);
        const unsigned int firstLowWord = convertLowWord(source[base]);
        destination[base + 1] = nextLowWord;
        destination[base] = firstLowWord;
        index += 2;
    }

    const long long signedCount = count;
    if (static_cast<long long>(index) >= signedCount)
        return;

    unsigned long long blocks = static_cast<unsigned long long>(
        (signedCount - static_cast<long long>(index) - 1) / 4 + 1);
    unsigned long long position = index;
    do {
        float inputs[4];
        float values[4];
        for (int lane = 0; lane < 4; ++lane)
            inputs[lane] = source[position + static_cast<unsigned>(lane)];
        for (int lane = 0; lane < 4; ++lane) {
            const float scaled = detail::MultiplyFloat32(multiplier, inputs[lane]);
            values[lane] = detail::AddFloat32(scaled, bias);
        }
        for (int lane = 0; lane < 4; ++lane) {
            const std::int64_t converted =
                detail::TruncateFloatToInt64(values[lane]);
            destination[position + static_cast<unsigned>(lane)] =
                static_cast<unsigned int>(converted);
        }
        position += 4;
    } while (--blocks != 0);
}

#if 0  // Retained packed SSE conversion and scalar-tail implementation.
void ConvertPamScaledValuesPacked(
    float bias,
    float multiplier,
    const float* source,
    unsigned int* destination,
    int count)
{
    const __m128 biasLane = _mm_set_ss(bias);
    const __m128 multiplierLane = _mm_set_ss(multiplier);
    const __m128 packedBias = _mm_shuffle_ps(biasLane, biasLane, 0);
    const __m128 packedMultiplier = _mm_shuffle_ps(multiplierLane, multiplierLane, 0);
    unsigned int remaining = static_cast<unsigned int>(count);

    if (count >= 4) {
        unsigned long long groups = static_cast<unsigned int>(count) >> 2;
        remaining &= 3u;
        do {
            __m128 values = _mm_loadu_ps(source);
            source += 4;
            values = _mm_mul_ps(values, packedMultiplier);
            values = _mm_add_ps(values, packedBias);
            const __m128i converted = _mm_cvttps_epi32(values);
            _mm_storeu_si128(reinterpret_cast<__m128i*>(destination), converted);
            destination += 4;
        } while (--groups != 0);
    }

    if (remaining >= 1u && remaining <= 3u) {
        for (unsigned int index = 0; index < remaining; ++index) {
            __m128 value = _mm_mul_ss(multiplierLane, _mm_load_ss(source + index));
            value = _mm_add_ss(value, biasLane);
            const unsigned int lowWord =
                static_cast<unsigned int>(_mm_cvttss_si32(value)) & 0xffffu;
            _mm_storeu_si32(destination + index,
                           _mm_cvtsi32_si128(static_cast<int>(lowWord)));
        }
    }
}
#endif

void ConvertPamScaledValuesPacked(
    float bias,
    float multiplier,
    const float* source,
    unsigned int* destination,
    int count)
{
    const auto truncateToInt32 = [](const float value) noexcept {
#if FLT_EVAL_METHOD == 0
        // Native invalid conversions yield INT_MIN; keep the C++ cast in range.
        const float bounded = value >= -2147483648.0f && value < 2147483648.0f
            ? value : -2147483648.0f;
        return static_cast<std::int32_t>(bounded);
#else
        return detail::TruncateFloatToInt32(value);
#endif
    };
    unsigned int remaining = static_cast<unsigned int>(count);
    unsigned int position = 0;
    if (count >= 4) {
        unsigned long long groups = static_cast<unsigned int>(count) >> 2;
        remaining &= 3u;
        do {
            float inputs[4];
            float values[4];
            for (unsigned int lane = 0; lane < 4; ++lane)
                inputs[lane] = source[lane];
            for (unsigned int lane = 0; lane < 4; ++lane) {
#if FLT_EVAL_METHOD == 0
                // 418210 rounds the product before adding the bias, without fusion.
                const float product = inputs[lane] * multiplier;
                values[lane] = product + bias;
#else
                values[lane] = detail::AddFloat32(
                    detail::MultiplyFloat32(inputs[lane], multiplier), bias);
#endif
            }
            unsigned int converted[4];
            for (unsigned int lane = 0; lane < 4; ++lane)
                converted[lane] = static_cast<unsigned int>(
                    truncateToInt32(values[lane]));
            for (unsigned int lane = 0; lane < 4; ++lane)
                destination[lane] = converted[lane];
            source += 4;
            destination += 4;
            position += 4;
        } while (--groups != 0);
    }

    if (remaining >= 1u && remaining <= 3u) {
        for (unsigned int lane = 0; lane < remaining; ++lane) {
#if FLT_EVAL_METHOD == 0
            const float scaled = multiplier * source[lane];
            const float biased = scaled + bias;
#else
            const float scaled = detail::MultiplyFloat32(
                multiplier, source[lane]);
            const float biased = detail::AddFloat32(scaled, bias);
#endif
            const unsigned int lowWord = static_cast<unsigned int>(
                truncateToInt32(biased)) & 0xffffu;
            destination[lane] = lowWord;
        }
    }
    (void)position;
}

}  // namespace catb::aac::recovered
