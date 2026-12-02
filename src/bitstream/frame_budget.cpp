#include "frame_budget.h"

#include "detail/portable_numeric.h"

#include <cstdint>
#include <cstring>
// #include <xmmintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {
namespace {

static_assert(sizeof(int) == 4);

int signedFromBits(std::uint32_t bits)
{
    return static_cast<int>(bits <= 0x7fffffffu
        ? static_cast<std::int64_t>(bits)
        : static_cast<std::int64_t>(bits) - 0x100000000LL);
}

int loadWord(const void* state, std::size_t index)
{
    int value;
    std::memcpy(&value, static_cast<const unsigned char*>(state) + index * sizeof(value),
                sizeof(value));
    return value;
}

void storeWord(void* state, std::size_t index, int value)
{
    std::memcpy(static_cast<unsigned char*>(state) + index * sizeof(value), &value,
                sizeof(value));
}

int scaledNumerator(const void* state)
{
    const std::uint32_t bits = static_cast<std::uint32_t>(loadWord(state, 2));
    const std::uint32_t shifted = (bits >> 3) |
        ((bits & 0x80000000u) != 0 ? 0xe0000000u : 0u);
    return signedFromBits(shifted * static_cast<std::uint32_t>(loadWord(state, 1)));
}

float subtractScalar(float first, float second)
{
    return detail::SubtractFloat32(first, second);
}

float addScalar(float first, float second)
{
    return detail::AddFloat32(first, second);
}

float multiplyScalar(float first, float second)
{
    return detail::MultiplyFloat32(first, second);
}

float divideScalar(float first, float second)
{
    return detail::DivideFloat32(first, second);
}

float clampToSegment(float ratio, float low, float high)
{
    // Retain MINSS/MAXSS second-operand behavior for ties and NaNs.
    const float upper = detail::MaxFloat32SecondOnTie(low, ratio);
    return detail::MinFloat32SecondOnTie(high, upper);
}

}  // namespace

int UpdateScaledDivisionStateAndOutput(void* state, void* output)
{
    auto* const outputBytes = static_cast<unsigned char*>(output);

    const int remainder = scaledNumerator(state) % loadWord(state, 3);
    storeWord(state, 0xd, signedFromBits(
        static_cast<std::uint32_t>(loadWord(state, 0xd)) -
        static_cast<std::uint32_t>(remainder)));
    const bool addDivisor = loadWord(state, 0xd) < 0;
    if (addDivisor) {
        storeWord(state, 0xd, signedFromBits(
            static_cast<std::uint32_t>(loadWord(state, 0xd)) +
            static_cast<std::uint32_t>(loadWord(state, 3))));
    }

    outputBytes[4] = static_cast<unsigned char>(addDivisor);

    const int quotient = scaledNumerator(state) / loadWord(state, 3);
    const int outputUnits = signedFromBits(static_cast<std::uint32_t>(quotient) +
                                         static_cast<unsigned int>(addDivisor));
    storeWord(output, 0, outputUnits);
    storeWord(output, 4, loadWord(state, 0xc));
    storeWord(output, 3, loadWord(state, 0xb));
    return signedFromBits(static_cast<std::uint32_t>(outputUnits) * 8u);
}

void RemapRatioThroughSegmentTable(
    int numerator,
    int denominator,
    const float* primaryTable,
    const float* secondaryTable,
    int tableSelector,
    float* firstOutput,
    float* secondOutput)
{
    // Keep the division evaluated even when an invalid selector writes no output.
    volatile float evaluatedRatio = detail::DivideFloat32(
        static_cast<float>(numerator), static_cast<float>(denominator));
    const float ratio = evaluatedRatio;

    if (tableSelector < 0)
        return;

    const float* table;
    if (tableSelector <= 1)
        table = primaryTable;
    else if (tableSelector == 2)
        table = secondaryTable;
    else if (tableSelector == 3)
        table = primaryTable;
    else
        return;

    const float inLow0 = table[0];
    const float inHigh0 = table[1];
    const float outLow0 = table[2];
    const float outHigh0 = table[3];
    const float clamped0 = clampToSegment(ratio, inLow0, inHigh0);
    const float outputSpan0 = subtractScalar(outHigh0, outLow0);
    const float inputSpan0 = subtractScalar(inHigh0, inLow0);
    const float scale0 = divideScalar(outputSpan0, inputSpan0);
    const float delta0 = subtractScalar(clamped0, inLow0);
    *firstOutput = subtractScalar(outHigh0, multiplyScalar(delta0, scale0));

    const float inLow1 = table[4];
    const float inHigh1 = table[5];
    const float outLow1 = table[6];
    const float outHigh1 = table[7];
    const float clamped1 = clampToSegment(ratio, inLow1, inHigh1);
    const float outputSpan1 = subtractScalar(outHigh1, outLow1);
    const float inputSpan1 = subtractScalar(inHigh1, inLow1);
    const float scale1 = divideScalar(outputSpan1, inputSpan1);
    const float delta1 = subtractScalar(clamped1, inLow1);
    *secondOutput = addScalar(multiplyScalar(delta1, scale1), outLow1);
}

}  // namespace catb::aac::recovered
