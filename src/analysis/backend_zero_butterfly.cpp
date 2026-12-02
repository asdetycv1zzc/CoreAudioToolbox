#include "backend_zero_butterfly.h"

#include <cstddef>
#include <cstdint>

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(float) == sizeof(std::uint32_t));

void butterflyFour(float* first, float* second, std::ptrdiff_t base,
                   std::ptrdiff_t stride)
{
    const float a0 = first[base];
    const float a1 = first[base + stride];
    const float a2 = first[base + stride * 2];
    const float a3 = first[base + stride * 3];

    const float a01 = a1 + a0;
    const float a0MinusA1 = a0 - a1;
    const float a23 = a2 + a3;
    const float a2MinusA3 = a2 - a3;
    const float a0Out = a01 + a23;
    const float a2Out = a01 - a23;

    first[base] = a0Out;
    first[base + stride * 2] = a2Out;

    const float b2 = second[base + stride * 2];
    const float b3 = second[base + stride * 3];
    const float b2MinusB3 = b2 - b3;
    const float b23 = b2 + b3;
    const float a1Out = a0MinusA1 + b2MinusB3;
    const float a3Out = a0MinusA1 - b2MinusB3;
    first[base + stride] = a1Out;
    first[base + stride * 3] = a3Out;

    const float b1 = second[base + stride];
    const float b0 = second[base];
    const float b01 = b1 + b0;
    const float b0MinusB1 = b0 - b1;
    const float b0Out = b01 + b23;
    const float b2Out = b01 - b23;
    const float b1Out = b0MinusB1 - a2MinusA3;
    const float b3Out = b0MinusB1 + a2MinusA3;

    second[base] = b0Out;
    second[base + stride * 2] = b2Out;
    second[base + stride] = b1Out;
    second[base + stride * 3] = b3Out;
}

void butterflyFourTwiddled(float* first, float* second,
                           std::ptrdiff_t base, std::ptrdiff_t subLength,
                           std::int32_t j, const float* twiddles)
{
    const std::ptrdiff_t lane = base + j;
    const std::ptrdiff_t lane1 = lane + subLength;
    const std::ptrdiff_t lane2 = lane + subLength * 2;
    const std::ptrdiff_t lane3 = lane + subLength * 3;

    const float a0 = first[lane];
    const float b0 = second[lane];
    const float a1 = first[lane1];
    const float b1 = second[lane1];
    const float a2 = first[lane2];
    const float b2 = second[lane2];
    const float a3 = first[lane3];
    const float b3 = second[lane3];

    const float c2 = twiddles[0];
    const float s2 = twiddles[1];
    const float c1 = twiddles[2];
    const float s1 = twiddles[3];
    const float c3 = twiddles[4];
    const float s3 = twiddles[5];

    const float t2Imag = a2 * s2 + c2 * b2;
    const float t2Real = a2 * c2 - b2 * s2;
    const float t1Real = c1 * a1 - s1 * b1;
    const float t3Real = c3 * a3 - s3 * b3;
    const float sumReal23 = t2Real + t3Real;
    const float diffReal23 = t2Real - t3Real;
    const float sumReal01 = a0 + t1Real;
    const float diffReal01 = a0 - t1Real;

    first[lane] = sumReal01 + sumReal23;
    first[lane2] = sumReal01 - sumReal23;

    const float t3Imag = s3 * a3 + c3 * b3;
    const float sumImag23 = t2Imag + t3Imag;
    const float diffImag23 = t2Imag - t3Imag;
    const float t1Imag = s1 * a1 + c1 * b1;
    const float diffImag01 = b0 - t1Imag;
    const float sumImag01 = b0 + t1Imag;

    first[lane1] = diffReal01 + diffImag23;
    first[lane3] = diffReal01 - diffImag23;
    second[lane2] = sumImag01 - sumImag23;
    second[lane] = sumImag01 + sumImag23;
    second[lane1] = diffImag01 - diffReal23;
    second[lane3] = diffImag01 + diffReal23;
}

void radixFourStage(float* first, float* second, std::int32_t count,
                    std::int32_t subLength, std::int32_t stageShift,
                    std::int32_t tripleCount, const float* coefficients)
{
    const std::int32_t groups = count >> stageShift;
    if (groups <= 0)
        return;

    const std::int32_t coefficientStride = tripleCount >> (stageShift - 1);
    for (std::int32_t group = 0; group < groups; ++group) {
        const std::ptrdiff_t base =
            static_cast<std::ptrdiff_t>(group) * subLength * 4;
        butterflyFour(first, second, base, subLength);

        for (std::int32_t j = 1; j < subLength; ++j) {
            const std::ptrdiff_t coefficientOffset =
                static_cast<std::ptrdiff_t>(j) * coefficientStride;
            butterflyFourTwiddled(first, second, base, subLength, j,
                                  coefficients + coefficientOffset);
        }
    }
}

void radixTwoRemainderStage(float* first, float* second,
                            std::int32_t span, std::int32_t groups,
                            std::int32_t coefficientStride,
                            const float* coefficients)
{
    const std::int32_t half = span >> 1;
    const std::ptrdiff_t blockSpan = static_cast<std::ptrdiff_t>(span) * 2;

    for (std::int32_t group = 0; group < groups; ++group) {
        const std::ptrdiff_t base = static_cast<std::ptrdiff_t>(group) * blockSpan;
        const std::ptrdiff_t firstHalf = base;
        const std::ptrdiff_t secondHalf = base + span;

        const float a0 = first[firstHalf];
        const float a1 = first[secondHalf];
        const float b0 = second[firstHalf];
        const float b1 = second[secondHalf];
        first[firstHalf] = a0 + a1;
        first[secondHalf] = a0 - a1;
        second[firstHalf] = b0 + b1;
        second[secondHalf] = b0 - b1;

        for (std::int32_t j = 1; j < half; ++j) {
            const std::ptrdiff_t left = base + j;
            const std::ptrdiff_t right = secondHalf + j;
            const float* const twiddle = coefficients +
                static_cast<std::ptrdiff_t>(j) * coefficientStride;
            const float c = twiddle[0];
            const float s = twiddle[1];
            const float rightReal = first[right];
            const float rightImag = second[right];
            const float realTerm = rightReal * c - rightImag * s;
            const float imagTerm = rightReal * s + c * rightImag;
            const float leftReal = first[left];
            const float leftImag = second[left];

            first[left] = leftReal + realTerm;
            first[right] = leftReal - realTerm;
            second[left] = leftImag + imagTerm;
            second[right] = leftImag - imagTerm;
        }

        const std::ptrdiff_t quarterLeft = base + half;
        const std::ptrdiff_t quarterRight = base + span + half;
        const float aQuarterLeft = first[quarterLeft];
        const float aQuarterRight = first[quarterRight];
        const float bQuarterLeft = second[quarterLeft];
        const float bQuarterRight = second[quarterRight];
        first[quarterLeft] = aQuarterLeft + bQuarterRight;
        first[quarterRight] = aQuarterLeft - bQuarterRight;
        second[quarterLeft] = bQuarterLeft - aQuarterRight;
        second[quarterRight] = bQuarterLeft + aQuarterRight;

        for (std::int32_t j = 1; j < half; ++j) {
            const std::ptrdiff_t left = quarterLeft + j;
            const std::ptrdiff_t right = quarterRight + j;
            const float* const twiddle = coefficients +
                static_cast<std::ptrdiff_t>(j) * coefficientStride;
            const float c = twiddle[0];
            const float s = twiddle[1];
            const float rightReal = first[right];
            const float rightImag = second[right];
            const float realTerm = rightReal * s + c * rightImag;
            const float imagTerm = s * rightImag - rightReal * c;
            const float leftReal = first[left];
            const float leftImag = second[left];

            first[left] = leftReal + realTerm;
            first[right] = leftReal - realTerm;
            second[left] = leftImag + imagTerm;
            second[right] = leftImag - imagTerm;
        }
    }
}

}  // namespace

void BackendZeroButterflyStage(float* first, float* second,
                               std::int32_t count, void* coefficients)
{
    std::int32_t tripleCount = count * 3;
    const std::int32_t initialGroups = count >> 2;
    for (std::int32_t group = 0; group < initialGroups; ++group) {
        butterflyFour(first, second,
                      static_cast<std::ptrdiff_t>(group) * 4, 1);
    }

    const float* const coefficientTable = static_cast<const float*>(coefficients);
    std::int32_t radixFourSpan = 4;
    std::int32_t nextStageShift = 4;
    for (std::int32_t subLength = 4; nextStageShift <= 12;
         subLength *= 4, nextStageShift += 2) {
        if ((count >> nextStageShift) <= 0)
            break;
        radixFourStage(first, second, count, subLength, nextStageShift,
                       tripleCount, coefficientTable);
        radixFourSpan = subLength * 4;
    }

    std::int32_t remainderGroups = count >> (nextStageShift - 1);
    std::int32_t remainderSpan = radixFourSpan;
    while (remainderGroups > 0) {
        const std::int32_t coefficientStride =
            tripleCount >> (nextStageShift - 2);
        radixTwoRemainderStage(first, second, remainderSpan, remainderGroups,
                               coefficientStride, coefficientTable);
        remainderGroups >>= 1;
        remainderSpan *= 2;
        ++nextStageShift;
    }
}

}  // namespace catb::aac::recovered
