#include "sample_arithmetic.h"

#include "detail/portable_numeric.h"

#include <cstdint>

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(int) == 4);
static_assert(sizeof(float) == 4);

int signedBits(std::uint32_t value) noexcept
{
    return value <= 0x7fffffffu
        ? static_cast<int>(value)
        : -1 - static_cast<int>(~value);
}

int wrappedProduct(int lhs, int rhs) noexcept
{
    return signedBits(static_cast<std::uint32_t>(lhs) *
                      static_cast<std::uint32_t>(rhs));
}

float multiplyScalar(float left, float right) noexcept
{
    /* Retained CPU-specific implementation, intentionally disabled:
#if defined(__GNUC__) && (defined(__i386__) || defined(__x86_64__))
    __asm__ volatile("mulss %1, %0" : "+x"(left) : "x"(right));
    return left;
#else
    return _mm_cvtss_f32(_mm_mul_ss(_mm_set_ss(left), _mm_set_ss(right)));
#endif
    */
    return detail::MultiplyFloat32(left, right);
}

}  // namespace

void MultiplyStridedElements(
    float* lhs,
    int lhsStride,
    float* rhs,
    int rhsStride,
    float* out,
    int outStride,
    int count,
    UnitStrideMultiply unitStrideTarget)
{
    if (lhsStride == 1 && rhsStride == 1 && outStride == 1) {
        unitStrideTarget(lhs, rhs, out, count);
        return;
    }

    int index = 0;
    if (count >= 4) {
        const std::uint32_t blockCount =
            ((static_cast<std::uint32_t>(count) - 4u) >> 2) + 1u;
        std::uint32_t remainingBlocks = blockCount;
        const int lhsOffset2 = wrappedProduct(lhsStride, 2);
        const int lhsOffset3 = wrappedProduct(lhsStride, 3);
        const int lhsBlockStep = wrappedProduct(lhsStride, 4);
        const int rhsOffset2 = wrappedProduct(rhsStride, 2);
        const int rhsOffset3 = wrappedProduct(rhsStride, 3);
        const int rhsBlockStep = wrappedProduct(rhsStride, 4);
        const int outOffset2 = wrappedProduct(outStride, 2);
        const int outOffset3 = wrappedProduct(outStride, 3);
        const int outBlockStep = wrappedProduct(outStride, 4);
        float* lhsCursor = lhs;
        float* rhsCursor = rhs;
        float* outCursor = out;

        do {
            const float rhs0 = rhsCursor[0];
            const float lhs0 = lhsCursor[0];
            outCursor[0] = multiplyScalar(rhs0, lhs0);

            const float rhs1 = rhsCursor[rhsStride];
            const float lhs1 = lhsCursor[lhsStride];
            outCursor[outStride] = multiplyScalar(rhs1, lhs1);

            const float lhs2 = lhsCursor[lhsOffset2];
            const float rhs2 = rhsCursor[rhsOffset2];
            outCursor[outOffset2] = multiplyScalar(lhs2, rhs2);

            const float rhs3 = rhsCursor[rhsOffset3];
            const float lhs3 = lhsCursor[lhsOffset3];
            outCursor[outOffset3] = multiplyScalar(rhs3, lhs3);

            rhsCursor += rhsBlockStep;
            lhsCursor += lhsBlockStep;
            outCursor += outBlockStep;
        } while (--remainingBlocks != 0);

        index = signedBits(blockCount * 4u);
    }

    if (index < count) {
        const int outOffset = wrappedProduct(index, outStride);
        const int rhsOffset = wrappedProduct(index, rhsStride);
        const int lhsOffset = wrappedProduct(index, lhsStride);
        std::uint32_t remainingTail = static_cast<std::uint32_t>(count) -
                                      static_cast<std::uint32_t>(index);
        float* outCursor = out + outOffset;
        float* rhsCursor = rhs + rhsOffset;
        float* lhsCursor = lhs + lhsOffset;

        do {
            const float rhsValue = *rhsCursor;
            rhsCursor += rhsStride;
            const float lhsValue = *lhsCursor;
            lhsCursor += lhsStride;
            *outCursor = multiplyScalar(rhsValue, lhsValue);
            outCursor += outStride;
        } while (--remainingTail != 0);
    }
}

}  // namespace catb::aac::recovered
