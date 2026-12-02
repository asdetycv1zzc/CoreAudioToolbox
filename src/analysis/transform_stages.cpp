#include "transform_stages.h"

#include <cstddef>
#include <cstring>

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(float) == sizeof(std::uint32_t));

float xorFloatBits(float value, std::uint32_t mask)
{
    std::uint32_t bits;
    std::memcpy(&bits, &value, sizeof(bits));
    bits ^= mask;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

void xorFloatAt(float* values, std::uint32_t index, std::uint32_t mask)
{
    std::uint32_t bits;
    std::memcpy(&bits, values + index, sizeof(bits));
    bits ^= mask;
    std::memcpy(values + index, &bits, sizeof(bits));
}

}  // namespace

void FoldDualPre(
    const float* a,
    const float* b,
    const float* coefficients,
    const FloatPair* scratchFirstPair,
    const FloatPair* scratchSecondPair,
    float scale,
    std::uint32_t count,
    std::uint32_t signXorMask)
{
    const std::uint32_t half = count >> 1;
    if (half == 0)
        return;

    float* const first0 = scratchFirstPair->first;
    float* const first1 = scratchFirstPair->second;
    float* const second0 = scratchSecondPair->first;
    float* const second1 = scratchSecondPair->second;

    std::uint32_t front = 0;
    std::uint32_t output = 0;
    do {
        const std::uint32_t outerRight = half + 1u + front;
        const float bOuterRight = b[outerRight];
        const float aOuterRight = a[outerRight];
        const std::uint32_t innerFarLeft = half - front - 2u;
        const float bInnerFarLeft = b[innerFarLeft];
        const std::uint32_t innerLeft = half - front - 1u;
        const float bInnerLeft = b[innerLeft];
        const float bRight = b[outerRight - 1u];
        const float aRight = a[outerRight - 1u];
        const float bSignedDifference = xorFloatBits(bInnerLeft, signXorMask) - bRight;
        const float aInnerLeft = a[innerLeft];
        const float bDifference = bRight - bInnerLeft;
        const float aInnerFarLeft = a[innerFarLeft];
        const float scaledNext = scale * coefficients[outerRight - half];
        const float aDifference = aInnerLeft - aRight;
        const float aSignedDifference = xorFloatBits(aInnerLeft, signXorMask) - aRight;
        const float scaledCurrent = scale * coefficients[front];
        const float aFarDifference = aInnerFarLeft - aOuterRight;
        const float aFarSignedDifference =
            xorFloatBits(aInnerFarLeft, signXorMask) - aOuterRight;

        const float firstFrontProduct = aDifference * scaledNext;
        const float secondFrontProduct = bSignedDifference * scaledCurrent;
        first0[output] = firstFrontProduct + secondFrontProduct;

        const float firstBackProduct = aDifference * scaledCurrent;
        const float secondBackProduct = bSignedDifference * scaledNext;
        first1[output] = firstBackProduct - secondBackProduct;

        const float bFarSignedDifference =
            xorFloatBits(bInnerFarLeft, signXorMask) - bOuterRight;
        const float bFarReverseDifference = bOuterRight - bInnerFarLeft;
        const float thirdFrontProduct = bDifference * scaledNext;
        const float fourthFrontProduct = aSignedDifference * scaledCurrent;
        second0[output] = thirdFrontProduct + fourthFrontProduct;

        const float thirdBackProduct = bDifference * scaledCurrent;
        const float fourthBackProduct = aSignedDifference * scaledNext;
        second1[output] = thirdBackProduct - fourthBackProduct;

        const float scaledTailNext = scale * coefficients[count - front - 1u];
        const float scaledTailCurrent = scale * coefficients[count - front - 2u];
        const std::uint32_t back = half - output - 1u;

        const float firstTailProduct = bFarSignedDifference * scaledTailNext;
        const float secondTailProduct = aFarDifference * scaledTailCurrent;
        first0[back] = firstTailProduct + secondTailProduct;

        const float firstTailBackProduct = bFarSignedDifference * scaledTailCurrent;
        const float secondTailBackProduct = aFarDifference * scaledTailNext;
        first1[back] = firstTailBackProduct - secondTailBackProduct;

        const float thirdTailProduct = aFarSignedDifference * scaledTailNext;
        const float fourthTailProduct = bFarReverseDifference * scaledTailCurrent;
        second0[back] = thirdTailProduct + fourthTailProduct;

        const float thirdTailBackProduct = aFarSignedDifference * scaledTailCurrent;
        const float fourthTailBackProduct = bFarReverseDifference * scaledTailNext;
        second1[back] = thirdTailBackProduct - fourthTailBackProduct;

        front += 2u;
        ++output;
    } while (front < half);
}

void FoldSinglePre(
    const float* a,
    const float* b,
    const float* coefficients,
    const FloatPair* outputPair,
    float scale,
    std::uint32_t count,
    std::uint32_t signXorMask)
{
    const std::uint32_t half = count >> 1;
    if (half == 0)
        return;

    float* const output0 = outputPair->first;
    float* const output1 = outputPair->second;

    std::uint32_t front = 0;
    std::uint32_t output = 0;
    do {
        const std::uint32_t next = front + 1u;
        const float coefficientNext = coefficients[next];
        const std::uint32_t farLeft = half - front - 2u;
        const std::uint32_t nearLeft = half - front - 1u;
        const float signedFarSum = xorFloatBits(
            b[next + half] + b[farLeft], signXorMask) * scale;
        const float coefficientCurrent = coefficients[front];
        const std::uint32_t nearRight = half + front;
        const std::uint32_t tailBase = count - front;
        const float farDifference = (a[farLeft] - a[next + half]) * scale;
        front += 2u;
        const float nearDifference = (a[nearLeft] - a[nearRight]) * scale;
        const float signedNearSum = xorFloatBits(
            b[nearRight] + b[nearLeft], signXorMask) * scale;

        const float firstFrontProduct = coefficientNext * nearDifference;
        const float secondFrontProduct = coefficientCurrent * signedNearSum;
        output0[output] = firstFrontProduct + secondFrontProduct;

        const float firstBackProduct = coefficientCurrent * nearDifference;
        const float secondBackProduct = coefficientNext * signedNearSum;
        output1[output] = firstBackProduct - secondBackProduct;

        const float tailNext = coefficients[tailBase - 1u];
        const float tailCurrent = coefficients[tailBase - 2u];
        const std::uint32_t back = half - output - 1u;

        const float firstTailProduct = tailCurrent * farDifference;
        const float secondTailProduct = tailNext * signedFarSum;
        output0[back] = firstTailProduct + secondTailProduct;

        const float firstTailBackProduct = tailCurrent * signedFarSum;
        const float secondTailBackProduct = tailNext * farDifference;
        output1[back] = firstTailBackProduct - secondTailBackProduct;

        ++output;
    } while (front < half);
}

void MixMid(
    const FloatPair* inputPair,
    const float* coefficients,
    float* output,
    std::uint32_t count)
{
    const std::uint32_t iterations = count >> 2;
    if (iterations == 0)
        return;

    const float* const first = inputPair->first;
    const float* const second = inputPair->second;
    const std::uint32_t half = count >> 1;

    const auto mixOne = [&](std::uint32_t i, bool grouped) {
        const std::uint32_t front = i * 2u;
        const std::uint32_t reversePair = half - i - 1u;
        const std::uint32_t reverseEven = count - front - 2u;
        const std::uint32_t reverseOdd = count - front - 1u;

        const float dataEven = coefficients[front];
        const float coefficientSecondFront = second[i];
        const float coefficientFirstReverse = first[reversePair];
        const float coefficientSecondReverse = second[reversePair];
        const float dataOdd = coefficients[front + 1u];
        const float coefficientFirstFront = first[i];
        const float dataReverseEven = coefficients[reverseEven];
        const float dataReverseOdd = coefficients[reverseOdd];

        const float frontFirstProduct = dataOdd * coefficientSecondFront;
        const float frontSecondProduct = dataEven * coefficientFirstFront;
        output[front] = frontFirstProduct + frontSecondProduct;

        const float reverseFirstProduct = dataReverseOdd * coefficientFirstReverse;
        const float reverseSecondProduct = dataReverseEven * coefficientSecondReverse;
        output[front + 1u] = reverseFirstProduct - reverseSecondProduct;

        if (grouped) {
            const float tailFirstProduct = dataOdd * coefficientFirstFront;
            const float tailSecondProduct = dataEven * coefficientSecondFront;
            output[reverseOdd] = tailFirstProduct - tailSecondProduct;

            const float backFirstProduct = dataReverseOdd * coefficientSecondReverse;
            const float backSecondProduct = dataReverseEven * coefficientFirstReverse;
            output[reverseEven] = backFirstProduct + backSecondProduct;
        } else {
            const float backFirstProduct = dataReverseOdd * coefficientSecondReverse;
            const float backSecondProduct = dataReverseEven * coefficientFirstReverse;
            output[reverseEven] = backFirstProduct + backSecondProduct;

            const float tailFirstProduct = dataOdd * coefficientFirstFront;
            const float tailSecondProduct = dataEven * coefficientSecondFront;
            output[reverseOdd] = tailFirstProduct - tailSecondProduct;
        }
    };

    std::uint32_t i = 0;
    if (iterations > 3u) {
        do {
            const std::uint32_t blockStart = i;
            mixOne(i, true);
            mixOne(i + 1u, true);
            mixOne(i + 2u, true);
            mixOne(i + 3u, true);
            i = blockStart + 4u;
        } while (i < iterations - 3u);
    }
    for (; i < iterations; ++i)
        mixOne(i, false);
}

void MixPost(
    const FloatPair* inputPair,
    const float* coefficients,
    float* output,
    std::uint32_t count,
    std::uint32_t signXorMask)
{
    MixMid(inputPair, coefficients, output, count);

    std::uint32_t remaining = count;
    std::uint32_t base = 1;
    if (remaining > 7u) {
        const std::uint32_t groups = remaining >> 3;
        std::uint32_t third = 5;
        for (std::uint32_t group = 0; group < groups; ++group) {
            remaining -= 8u;
            xorFloatAt(output, base, signXorMask);
            xorFloatAt(output, third - 2u, signXorMask);
            xorFloatAt(output, third, signXorMask);
            xorFloatAt(output, third + 2u, signXorMask);
            base += 8u;
            third += 8u;
        }
    }

    while (remaining != 0) {
        xorFloatAt(output, base, signXorMask);
        base += 2u;
        --remaining;
    }
}

void FoldDualPrePacked(
    const float* a, const float* b, const float* coefficients,
    const FloatPair* first, const FloatPair* second, const float scale,
    const std::uint32_t count, const std::uint32_t signXorMask)
{
    // 469750.c: eight samples from either side of the fold yield four
    // front and four back values in each complex pair.
    const std::uint32_t half = count >> 1;
    for (std::uint32_t front = 0, output = 0; front < half;
         front += 8, output += 4) {
        float aRight[8], aLeft[8], bRight[8], bLeft[8];
        std::memcpy(bRight, b + half + front, sizeof(bRight));
        std::memcpy(bLeft, b + half - front - 8, sizeof(bLeft));
        std::memcpy(aRight, a + half + front, sizeof(aRight));
        std::memcpy(aLeft, a + half - front - 8, sizeof(aLeft));
        float frontCoefficients[8];
        std::memcpy(frontCoefficients, coefficients + front,
                    sizeof(frontCoefficients));
        float firstReal[4], firstImaginary[4], secondReal[4], secondImaginary[4];
        for (std::uint32_t lane = 0; lane < 4; ++lane) {
            const std::uint32_t right = lane * 2;
            const std::uint32_t left = 7 - right;
            const float sumB = xorFloatBits(bRight[right] + bLeft[left], signXorMask);
            const float differenceA = aLeft[left] - aRight[right];
            const float sumA = xorFloatBits(aRight[right] + aLeft[left], signXorMask);
            const float differenceB = bRight[right] - bLeft[left];
            const float even = frontCoefficients[right] * scale;
            const float odd = frontCoefficients[right + 1] * scale;
            firstReal[lane] = odd * differenceA + even * sumB;
            firstImaginary[lane] = even * differenceA - odd * sumB;
            secondReal[lane] = even * sumA + odd * differenceB;
            secondImaginary[lane] = even * differenceB - odd * sumA;
        }
        std::memcpy(first->first + output, firstReal, sizeof(firstReal));
        std::memcpy(first->second + output, firstImaginary, sizeof(firstImaginary));
        std::memcpy(second->first + output, secondReal, sizeof(secondReal));
        std::memcpy(second->second + output, secondImaginary, sizeof(secondImaginary));

        float backCoefficients[8];
        std::memcpy(backCoefficients, coefficients + count - front - 8,
                    sizeof(backCoefficients));
        for (std::uint32_t lane = 0; lane < 4; ++lane) {
            const std::uint32_t left = lane * 2;
            const std::uint32_t right = 7 - left;
            const float sumB = xorFloatBits(bRight[right] + bLeft[left], signXorMask);
            const float differenceA = aLeft[left] - aRight[right];
            const float sumA = xorFloatBits(aRight[right] + aLeft[left], signXorMask);
            const float differenceB = bRight[right] - bLeft[left];
            const float even = backCoefficients[left] * scale;
            const float odd = backCoefficients[left + 1] * scale;
            firstReal[lane] = even * differenceA + odd * sumB;
            firstImaginary[lane] = even * sumB - odd * differenceA;
            secondReal[lane] = odd * sumA + even * differenceB;
            secondImaginary[lane] = even * sumA - odd * differenceB;
        }
        const std::uint32_t back = half - output - 4;
        std::memcpy(first->first + back, firstReal, sizeof(firstReal));
        std::memcpy(first->second + back, firstImaginary, sizeof(firstImaginary));
        std::memcpy(second->first + back, secondReal, sizeof(secondReal));
        std::memcpy(second->second + back, secondImaginary, sizeof(secondImaginary));
    }
}

void FoldSinglePrePacked(
    const float* a, const float* b, const float* coefficients,
    const FloatPair* pair, const float scale, const std::uint32_t count,
    const std::uint32_t signXorMask)
{
    // 46A460 scales the folded samples, whereas 469750 scales coefficients.
    const std::uint32_t half = count >> 1;
    for (std::uint32_t front = 0, output = 0; front < half;
         front += 8, output += 4) {
        float aRight[8], aLeft[8], bRight[8], bLeft[8];
        std::memcpy(bRight, b + half + front, sizeof(bRight));
        std::memcpy(bLeft, b + half - front - 8, sizeof(bLeft));
        std::memcpy(aRight, a + half + front, sizeof(aRight));
        std::memcpy(aLeft, a + half - front - 8, sizeof(aLeft));
        float frontCoefficients[8];
        std::memcpy(frontCoefficients, coefficients + front,
                    sizeof(frontCoefficients));
        float real[4], imaginary[4];
        for (std::uint32_t lane = 0; lane < 4; ++lane) {
            const std::uint32_t right = lane * 2;
            const std::uint32_t left = 7 - right;
            const float sum = xorFloatBits(bRight[right] + bLeft[left], signXorMask) * scale;
            const float difference = (aLeft[left] - aRight[right]) * scale;
            const float even = frontCoefficients[right];
            const float odd = frontCoefficients[right + 1];
            real[lane] = odd * difference + even * sum;
            imaginary[lane] = even * difference - odd * sum;
        }
        std::memcpy(pair->first + output, real, sizeof(real));
        std::memcpy(pair->second + output, imaginary, sizeof(imaginary));
        float backCoefficients[8];
        std::memcpy(backCoefficients, coefficients + count - front - 8,
                    sizeof(backCoefficients));
        for (std::uint32_t lane = 0; lane < 4; ++lane) {
            const std::uint32_t left = lane * 2;
            const std::uint32_t right = 7 - left;
            const float sum = xorFloatBits(bRight[right] + bLeft[left], signXorMask) * scale;
            const float difference = (aLeft[left] - aRight[right]) * scale;
            const float even = backCoefficients[left];
            const float odd = backCoefficients[left + 1];
            real[lane] = even * difference + odd * sum;
            imaginary[lane] = even * sum - odd * difference;
        }
        const std::uint32_t back = half - output - 4;
        std::memcpy(pair->first + back, real, sizeof(real));
        std::memcpy(pair->second + back, imaginary, sizeof(imaginary));
    }
}

void MixMidPacked(
    const FloatPair* pair, const float* coefficients, float* output,
    const std::uint32_t count)
{
    // 46A180.c loads both four-value complex blocks and both eight-value
    // coefficient blocks before publishing four consecutive output quartets.
    const std::uint32_t half = count >> 1;
    for (std::uint32_t front = 0, input = 0; front < half;
         front += 8, input += 4) {
        float firstFront[4], secondFront[4], firstBack[4], secondBack[4];
        std::memcpy(firstFront, pair->first + input, sizeof(firstFront));
        std::memcpy(secondFront, pair->second + input, sizeof(secondFront));
        std::memcpy(firstBack, pair->first + half - input - 4, sizeof(firstBack));
        std::memcpy(secondBack, pair->second + half - input - 4, sizeof(secondBack));
        float frontCoefficients[8], backCoefficients[8];
        std::memcpy(frontCoefficients, coefficients + front, sizeof(frontCoefficients));
        const std::uint32_t back = count - front - 8;
        std::memcpy(backCoefficients, coefficients + back, sizeof(backCoefficients));
        float frontValues[8], backValues[8];
        for (std::uint32_t lane = 0; lane < 4; ++lane) {
            const std::uint32_t even = lane * 2;
            const std::uint32_t reverse = 3 - lane;
            frontValues[even] = frontCoefficients[even + 1] * secondFront[lane] +
                frontCoefficients[even] * firstFront[lane];
            frontValues[even + 1] = backCoefficients[7 - even] * firstBack[reverse] -
                backCoefficients[6 - even] * secondBack[reverse];
            backValues[even] = backCoefficients[even + 1] * secondBack[lane] +
                backCoefficients[even] * firstBack[lane];
            backValues[even + 1] = frontCoefficients[7 - even] * firstFront[reverse] -
                frontCoefficients[6 - even] * secondFront[reverse];
        }
        std::memcpy(output + front, frontValues, sizeof(frontValues));
        std::memcpy(output + back, backValues, sizeof(backValues));
    }
}

void MixPostPacked(
    const FloatPair* pair, const float* coefficients, float* output,
    const std::uint32_t count, const std::uint32_t signXorMask)
{
    MixMidPacked(pair, coefficients, output, count);
    // 46AD30 initializes its vector from the captured 67A6F0 DWORDs:
    // 80000000 00000000 80000000 00000000. It flips the EVEN words.
    for (std::uint32_t block = 0; block + 4 <= count; block += 4) {
        xorFloatAt(output, block, signXorMask);
        xorFloatAt(output, block + 2, signXorMask);
    }
}

}  // namespace catb::aac::recovered
