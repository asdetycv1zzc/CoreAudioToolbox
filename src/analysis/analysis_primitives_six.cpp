#include "analysis_primitives.h"

#include "detail/portable_numeric.h"

#include <cstdint>

namespace catb::aac::recovered {
namespace {

float multiplyScalar(const float lhs, const float rhs) noexcept
{
    /* Retained SSE implementation, intentionally disabled:
    return _mm_cvtss_f32(
        _mm_mul_ss(_mm_set_ss(lhs), _mm_set_ss(rhs)));
    */
    return detail::MultiplyFloat32(lhs, rhs);
}

}  // namespace

/* Retained CPU-specific AVX target annotation, intentionally disabled:
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
__attribute__((target("avx")))
#endif
*/
std::int32_t MultiplyWindowSamplesSelectorSix(
    float* const lhs, float* const rhs, float* const output,
    const int count) noexcept
{
    if (lhs == nullptr || rhs == nullptr || output == nullptr)
        return -8;
    if (count <= 0)
        return -6;

    /* Retained CPU-specific alignment and AVX implementation, intentionally disabled:
    const std::uint32_t elementCount = static_cast<std::uint32_t>(count);
    std::uint32_t scalarPrefix = 0;
    std::uint32_t vector16End = 0;
    bool scalarOnly = elementCount < 16;

    if (!scalarOnly && elementCount < 0x39) {
        vector16End = elementCount & 0xfffffff0u;
    } else if (!scalarOnly) {
        const std::uint32_t misalignment =
            static_cast<std::uint32_t>(
                reinterpret_cast<std::uintptr_t>(output) & 0x1fu);
        if (misalignment != 0) {
            if ((misalignment & 3u) != 0) {
                scalarOnly = true;
            } else {
                scalarPrefix = (0x20u - misalignment) >> 2;
            }
        }

        if (!scalarOnly && elementCount < scalarPrefix + 16u)
            scalarOnly = true;
        if (!scalarOnly)
            vector16End = elementCount -
                ((elementCount - scalarPrefix) & 0xfu);
    }

    if (scalarOnly) {
        scalarPrefix = 0;
        vector16End = 0;
    }

    std::uint32_t index = 0;
    for (; index < scalarPrefix; ++index)
        output[index] = multiplyScalar(lhs[index], rhs[index]);

    for (; index < vector16End; index += 16) {
        const __m256 lhsLow = _mm256_loadu_ps(lhs + index);
        const __m256 lhsHigh = _mm256_loadu_ps(lhs + index + 8);
        const __m256 rhsLow = _mm256_loadu_ps(rhs + index);
        const __m256 rhsHigh = _mm256_loadu_ps(rhs + index + 8);
        const __m256 productLow = _mm256_mul_ps(lhsLow, rhsLow);
        const __m256 productHigh = _mm256_mul_ps(lhsHigh, rhsHigh);
        _mm256_storeu_ps(output + index, productLow);
        _mm256_storeu_ps(output + index + 8, productHigh);
    }

    if (!scalarOnly) {
        const std::uint32_t tailEnd = index +
            ((elementCount - index) & 0xfffffff8u);
        for (; index < tailEnd; index += 8) {
            const __m256 left = _mm256_loadu_ps(lhs + index);
            const __m256 right = _mm256_loadu_ps(rhs + index);
            _mm256_storeu_ps(output + index, _mm256_mul_ps(left, right));
        }
    }
    */
    for (std::int32_t index = 0; index < count; ++index)
        output[index] = multiplyScalar(lhs[index], rhs[index]);
    return 0;
}

}  // namespace catb::aac::recovered
