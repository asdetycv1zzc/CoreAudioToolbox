#include "analysis_primitives.h"
#include "backend_six_runtime.h"
#include "detail/portable_numeric.h"

#include <cstddef>
#include <cstdint>
#include <cstring>

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(float) == 4);
static_assert(sizeof(int) == 4);

int signedBits(const std::uint32_t bits) noexcept
{
    return bits <= 0x7FFFFFFFu
        ? static_cast<int>(bits)
        : -1 - static_cast<int>(~bits);
}

float multiplyScalar(const float lhs, const float rhs) noexcept
{
    /* Retained SSE implementation, intentionally disabled:
    return _mm_cvtss_f32(
        _mm_mul_ss(_mm_set_ss(lhs), _mm_set_ss(rhs)));
    */
    return detail::MultiplyFloat32(lhs, rhs);
}

/* Retained SSE implementation, intentionally disabled:
int backendZeroUnitStrideMultiply(
    float* const lhs, float* const rhs, float* const output,
    const int count) noexcept
{
    if (lhs == nullptr || rhs == nullptr || output == nullptr)
        return -8;
    if (count <= 0)
        return -6;

    const std::uint64_t elementCount = static_cast<std::uint32_t>(count);
    std::uint64_t index = 0;
    if (elementCount > 7) {
        const std::uint32_t outputMisalignment = static_cast<std::uint32_t>(
            reinterpret_cast<std::uintptr_t>(output) & 0xFu);
        std::uint32_t prefix = 0;
        bool vectorPath = true;
        if (outputMisalignment != 0) {
            if ((outputMisalignment & 3u) != 0) {
                vectorPath = false;
            } else {
                prefix = (16u - outputMisalignment) >> 2;
            }
        }

        if (vectorPath && static_cast<std::uint64_t>(prefix) + 8 <= elementCount) {
            const std::uint32_t countBits = static_cast<std::uint32_t>(count);
            const std::uint32_t prefixRemainder = (countBits - prefix) & 7u;
            const std::uint64_t vectorEnd = countBits - prefixRemainder;
            for (; index < prefix; ++index)
                output[index] = multiplyScalar(lhs[index], rhs[index]);
            const bool rhsAligned =
                (reinterpret_cast<std::uintptr_t>(rhs + prefix) & 0xFu) == 0;
            const std::uint64_t vectorStart = prefix;
            index = vectorStart;
            do {
                const __m128 lhsFirst = _mm_loadu_ps(lhs + index);
                const __m128 lhsSecond = _mm_loadu_ps(lhs + index + 4);
                const __m128 rhsFirst = rhsAligned
                    ? _mm_load_ps(rhs + index) : _mm_loadu_ps(rhs + index);
                const __m128 rhsSecond = rhsAligned
                    ? _mm_load_ps(rhs + index + 4) : _mm_loadu_ps(rhs + index + 4);
                const __m128 productFirst = _mm_mul_ps(lhsFirst, rhsFirst);
                const __m128 productSecond = _mm_mul_ps(lhsSecond, rhsSecond);
                _mm_store_ps(output + index, productFirst);
                _mm_store_ps(output + index + 4, productSecond);
                index += 8;
            } while (index < vectorEnd);
        }
    }

    for (; index < elementCount; ++index)
        output[index] = multiplyScalar(lhs[index], rhs[index]);
    return 0;
}
*/

int backendZeroUnitStrideMultiply(
    float* const lhs, float* const rhs, float* const output,
    const int count) noexcept
{
    if (lhs == nullptr || rhs == nullptr || output == nullptr)
        return -8;
    if (count <= 0)
        return -6;
    for (int index = 0; index < count; ++index)
        output[index] = multiplyScalar(lhs[index], rhs[index]);
    return 0;
}

void unitStrideMultiplyBinding(
    float* const lhs, float* const rhs, float* const output,
    const int count) noexcept
{
    (void)backendZeroUnitStrideMultiply(lhs, rhs, output, count);
}

void nativeUnitStrideMultiplyBinding(
    float* const lhs, float* const rhs, float* const output,
    const int count) noexcept
{
    if (NativeAnalysisBackendSelector() == 6) {
        (void)MultiplyWindowSamplesSelectorSix(lhs, rhs, output, count);
        return;
    }
    (void)backendZeroUnitStrideMultiply(lhs, rhs, output, count);
}

/* Retained SSE aligned-zero implementation, intentionally disabled:
void* zeroBufferBytesCpu0(void* const destination, int count) noexcept
{
    if (count <= 0)
        return destination;

    auto* bytes = static_cast<unsigned char*>(destination);
    while ((reinterpret_cast<std::uintptr_t>(bytes) & 3u) != 0) {
        *bytes++ = 0;
        if (--count == 0)
            return destination;
    }

    const std::uint64_t tailCount = static_cast<std::uint32_t>(count) & 0x1Fu;
    const std::uint64_t bulkBytes =
        static_cast<std::uint32_t>(count) - tailCount;
    const std::uint64_t dwordCount = bulkBytes / 4;
    const __m128i zero = _mm_setzero_si128();
    if (dwordCount != 0) {
        std::uint64_t prefix = 0;
        bool vectorPath = dwordCount >= 4;
        const unsigned int misalignment = static_cast<unsigned int>(
            reinterpret_cast<std::uintptr_t>(bytes) & 0xFu);
        if (vectorPath && misalignment != 0) {
            if ((misalignment & 3u) != 0)
                vectorPath = false;
            else
                prefix = (16u - misalignment) / 4u;
        }
        if (vectorPath && dwordCount < prefix + 4)
            vectorPath = false;

        std::uint64_t index = 0;
        if (vectorPath) {
            for (; index < prefix; ++index)
                _mm_storeu_si32(bytes + index * 4, zero);
            const std::uint64_t vectorEnd =
                dwordCount - ((dwordCount - prefix) & 3u);
            do {
                _mm_store_si128(reinterpret_cast<__m128i*>(bytes + index * 4), zero);
                index += 4;
            } while (index < vectorEnd);
        }
        for (; index < dwordCount; ++index)
            _mm_storeu_si32(bytes + index * 4, zero);
    }

    if (tailCount != 0) {
        unsigned char* const tail = bytes + bulkBytes;
        std::uint64_t prefix = 0;
        bool vectorPath = tailCount >= 16;
        if (vectorPath) {
            const std::uint64_t misalignment =
                reinterpret_cast<std::uintptr_t>(tail) & 0xFu;
            if (misalignment != 0)
                prefix = 16 - misalignment;
            if (tailCount < prefix + 16)
                vectorPath = false;
        }
        std::uint64_t index = 0;
        if (vectorPath) {
            for (; index < prefix; ++index)
                tail[index] = 0;
            const std::uint64_t vectorEnd =
                tailCount - ((tailCount - prefix) & 0xFu);
            do {
                _mm_store_si128(reinterpret_cast<__m128i*>(tail + index), zero);
                index += 16;
            } while (index < vectorEnd);
        }
        for (; index < tailCount; ++index)
            tail[index] = 0;
    }
    return destination;
}
*/

void* zeroBufferBytesCpu0(void* const destination, const int count) noexcept
{
    if (count <= 0)
        return destination;
    return std::memset(destination, 0, static_cast<std::uint32_t>(count));
}

int backendZeroProcessRegion(void* const destination,
                             const int elementCount) noexcept
{
    if (destination == nullptr)
        return -8;
    if (elementCount < 1)
        return -6;

    const std::uint32_t byteCountBits =
        static_cast<std::uint32_t>(elementCount) << 2;
    const int byteCount = signedBits(byteCountBits);
    (void)zeroBufferBytesCpu0(destination, byteCount);
    return 0;
}

void processRegionBinding(float* const samples, const int count) noexcept
{
    (void)backendZeroProcessRegion(samples, count);
}

}  // namespace

const AnalysisWindowBindings& BackendZeroAnalysisWindowBindings() noexcept
{
    static const AnalysisWindowBindings bindings{
        &unitStrideMultiplyBinding,
        &processRegionBinding
    };
    return bindings;
}

const AnalysisWindowBindings& NativeAnalysisWindowBindings() noexcept
{
    static const AnalysisWindowBindings bindings{
        &nativeUnitStrideMultiplyBinding,
        &processRegionBinding
    };
    return bindings;
}

}  // namespace catb::aac::recovered
