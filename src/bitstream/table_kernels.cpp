#include "table_kernels.h"

namespace catb::aac::recovered {

void AccumulatePairTableSums(
    const int* values,
    int valueCount,
    int* out,
    const AccumulatePairTableSumsTableBindings& tables)
{
    const int* const table8 = tables.table8;
    const int* const table13 = tables.table13;
    const int* const table17 = tables.table17;

    unsigned sum8 = 0;
    unsigned sum13 = 0;
    unsigned sum17 = 0;
    unsigned nonzeroCount = 0;

    for (long long i = 0; i < valueCount; i += 2)
    {
        const int a = values[i];
        const int b = values[i + 1];

        const unsigned aSign = static_cast<unsigned>(a >> 31);
        const unsigned bSign = static_cast<unsigned>(b >> 31);
        const int aMagnitude = static_cast<int>((static_cast<unsigned>(a) ^ aSign) - aSign);
        const int bMagnitude = static_cast<int>((static_cast<unsigned>(b) ^ bSign) - bSign);

        const long long aIndex = static_cast<long long>(aMagnitude);
        const long long bIndex = static_cast<long long>(bMagnitude);

        sum8 += static_cast<unsigned>(table8[aIndex * 8 + bIndex]);
        sum13 += static_cast<unsigned>(table13[aIndex * 13 + bIndex]);
        sum17 += static_cast<unsigned>(table17[aIndex * 17 + bIndex]);

        nonzeroCount += (aMagnitude != 0) ? 1u : 0u;
        nonzeroCount += (bMagnitude != 0) ? 1u : 0u;
    }

    const unsigned high8 = static_cast<unsigned>(static_cast<int>(sum8) >> 16);
    const unsigned high13 = static_cast<unsigned>(static_cast<int>(sum13) >> 16);

    out[1] = 0x1FFFFFFF;
    out[2] = 0x1FFFFFFF;
    out[3] = 0x1FFFFFFF;
    out[4] = 0x1FFFFFFF;
    out[5] = 0x1FFFFFFF;
    out[6] = 0x1FFFFFFF;
    out[7] = static_cast<int>(high8 + nonzeroCount);
    out[8] = static_cast<int>((sum8 & 0xFFFFu) + nonzeroCount);
    out[9] = static_cast<int>(high13 + nonzeroCount);
    out[10] = static_cast<int>((sum13 & 0xFFFFu) + nonzeroCount);
    out[11] = static_cast<int>(sum17 + nonzeroCount);
}

void accumulateCoefficientCostStatistics(
    const int* coefficients,
    int coefficientCount,
    unsigned int* statistics,
    const CoefficientCostStatisticsTableBindings& tables)
{
    const unsigned int* const quadCostTable = tables.quadCostTable;
    const unsigned int* const pairCostTable = tables.pairCostTable;
    const unsigned int (*const pairLowBitCostTable)[2] = tables.pairLowBitCostTable;
    const unsigned int (*const pairLowBitExtraCostTable)[2] = tables.pairLowBitExtraCostTable;

    unsigned int pairCostTotal = 0;
    unsigned int pairLowBitExtraCostTotal = 0;
    unsigned int quadCostByte0Total = 0;
    unsigned int quadCostByte1Total = 0;
    unsigned int quadCostByte2Total = 0;
    unsigned int quadCostByte3Total = 0;
    unsigned int pairLowBitCostByte0Total = 0;
    unsigned int pairLowBitCostByte1Total = 0;
    unsigned int pairLowBitCostByte2Total = 0;
    unsigned int pairLowBitCostByte3Total = 0;
    unsigned int oddCoefficientCount = 0;

    const int* quad = coefficients;
    int remainingQuadCount = coefficientCount >> 2;

    do
    {
        const int batchQuadCount = remainingQuadCount > 16 ? 16 : remainingQuadCount;
        remainingQuadCount -= batchQuadCount;

        unsigned int quadCost = 0;
        unsigned int pairLowBitCost = 0;

        for (int quadIndex = 0; quadIndex < batchQuadCount; ++quadIndex)
        {
            const long long coefficient0 = quad[0];
            const long long coefficient1 = quad[1];
            const long long coefficient2 = quad[2];
            const long long coefficient3 = quad[3];
            quad += 4;

            const long long firstPairIndex = 4 * (coefficient0 + 1) + (coefficient1 + 1);
            const long long secondPairIndex = 4 * (coefficient2 + 1) + (coefficient3 + 1);

            quadCost += quadCostTable[16 * firstPairIndex + secondPairIndex];
            pairCostTotal +=
                pairCostTable[firstPairIndex] + pairCostTable[secondPairIndex];

            const unsigned int lowBit0 = static_cast<unsigned int>(coefficient0 & 1);
            const unsigned int lowBit1 = static_cast<unsigned int>(coefficient1 & 1);
            const unsigned int lowBit2 = static_cast<unsigned int>(coefficient2 & 1);
            const unsigned int lowBit3 = static_cast<unsigned int>(coefficient3 & 1);

            pairLowBitCost +=
                pairLowBitCostTable[lowBit0][lowBit1] +
                pairLowBitCostTable[lowBit2][lowBit3];
            pairLowBitExtraCostTotal +=
                pairLowBitExtraCostTable[lowBit0][lowBit1] +
                pairLowBitExtraCostTable[lowBit2][lowBit3];
            oddCoefficientCount += lowBit0 + lowBit1 + lowBit2 + lowBit3;
        }

        quadCostByte0Total += quadCost & 0xFFu;
        quadCostByte1Total += (quadCost >> 8) & 0xFFu;
        quadCostByte2Total += (quadCost >> 16) & 0xFFu;
        quadCostByte3Total += quadCost >> 24;

        pairLowBitCostByte0Total += pairLowBitCost & 0xFFu;
        pairLowBitCostByte1Total += (pairLowBitCost >> 8) & 0xFFu;
        pairLowBitCostByte2Total += (pairLowBitCost >> 16) & 0xFFu;
        pairLowBitCostByte3Total += pairLowBitCost >> 24;
    } while (remainingQuadCount > 0);

    statistics[1] = quadCostByte1Total;
    statistics[2] = quadCostByte0Total;
    statistics[3] = oddCoefficientCount + quadCostByte3Total;
    statistics[4] = oddCoefficientCount + quadCostByte2Total;
    statistics[5] = static_cast<unsigned int>(static_cast<int>(pairCostTotal) >> 16);
    statistics[6] = pairCostTotal & 0xFFFFu;
    statistics[7] = oddCoefficientCount + pairLowBitCostByte1Total;
    statistics[8] = oddCoefficientCount + pairLowBitCostByte0Total;
    statistics[9] = oddCoefficientCount + pairLowBitCostByte3Total;
    statistics[10] = oddCoefficientCount + pairLowBitCostByte2Total;
    statistics[11] = oddCoefficientCount + pairLowBitExtraCostTotal;
}

void FillScaledCodebookLengths(
    void* unused,
    std::int32_t coefficientCount,
    std::int32_t* scaledLengths,
    const ScaledCodebookLengthTableValues& tableValues)
{
    const std::uint32_t quarterCount = static_cast<std::uint32_t>(coefficientCount >> 2);
    const std::uint32_t doubledQuarterCount = quarterCount * 2u;

    const std::uint32_t packedLengths1And2 = tableValues.packedLengths1And2;
    const std::uint32_t packedLengths3And4 = tableValues.packedLengths3And4;
    const std::uint32_t packedLengths5And6 = tableValues.packedLengths5And6;
    const std::uint32_t packedLengths7And8 = tableValues.packedLengths7And8;
    const std::uint32_t packedLengths9And10 = tableValues.packedLengths9And10;
    const std::uint32_t cost11 = tableValues.cost11;

    const std::uint32_t scaled1And2 = packedLengths1And2 * quarterCount;
    const std::uint32_t scaled3And4 = packedLengths3And4 * quarterCount;
    const std::uint32_t scaled5And6 = packedLengths5And6 * doubledQuarterCount;
    const std::uint32_t scaled7And8 = packedLengths7And8 * doubledQuarterCount;
    const std::uint32_t scaled9And10 = packedLengths9And10 * doubledQuarterCount;
    const std::uint32_t scaled11 = cost11 * doubledQuarterCount;

    scaledLengths[1] = static_cast<std::int32_t>(scaled1And2) >> 16;
    scaledLengths[2] = static_cast<std::int32_t>(scaled1And2 & 0xFFFFu);
    scaledLengths[3] = static_cast<std::int32_t>(scaled3And4) >> 16;
    scaledLengths[4] = static_cast<std::int32_t>(scaled3And4 & 0xFFFFu);
    scaledLengths[5] = static_cast<std::int32_t>(scaled5And6) >> 16;
    scaledLengths[6] = static_cast<std::int32_t>(scaled5And6 & 0xFFFFu);
    scaledLengths[7] = static_cast<std::int32_t>(scaled7And8) >> 16;
    scaledLengths[8] = static_cast<std::int32_t>(scaled7And8 & 0xFFFFu);
    scaledLengths[9] = static_cast<std::int32_t>(scaled9And10) >> 16;
    scaledLengths[10] = static_cast<std::int32_t>(scaled9And10 & 0xFFFFu);
    scaledLengths[11] = static_cast<std::int32_t>(scaled11);
}

void accumulateQuadStatistics(
    const int* values,
    int count,
    std::uint32_t* statistics,
    const QuadStatisticsTableBindings& tables)
{
    const std::uint32_t* const pairTable9 = tables.pairTable9;
    const std::uint32_t* const radix3Table = tables.radix3Table;
    const std::uint32_t* const pairTable8 = tables.pairTable8;
    const std::uint32_t* const pairTable13 = tables.pairTable13;
    const std::uint32_t* const pairTable17 = tables.pairTable17;

    const auto magnitude = [](int value) -> std::int64_t
    {
        if (value < 0)
        {
            return static_cast<std::int32_t>(0u - static_cast<std::uint32_t>(value));
        }
        return static_cast<std::int64_t>(value);
    };

    const auto highHalf = [](std::uint32_t value) -> std::uint32_t
    {
        return static_cast<std::uint32_t>(static_cast<std::int32_t>(value) >> 16);
    };

    std::uint32_t pairSum9 = 0;
    std::uint32_t radixSum = 0;
    std::uint32_t pairSum8 = 0;
    std::uint32_t pairSum13 = 0;
    std::uint32_t pairSum17 = 0;
    std::uint32_t nonzeroCount = 0;

    for (std::int64_t index = 0; index < count; index += 4)
    {
        const int first = values[index];
        const int second = values[index + 1];
        const int third = values[index + 2];
        const int fourth = values[index + 3];

        const std::int64_t firstMagnitude = magnitude(first);
        const std::int64_t secondMagnitude = magnitude(second);
        const std::int64_t thirdMagnitude = magnitude(third);
        const std::int64_t fourthMagnitude = magnitude(fourth);

        pairSum9 += pairTable9[static_cast<std::int64_t>(first) * 9 + second] +
                    pairTable9[static_cast<std::int64_t>(third) * 9 + fourth];

        radixSum += radix3Table[((firstMagnitude * 3 + secondMagnitude) * 3 + thirdMagnitude) * 3 +
                                fourthMagnitude];

        pairSum8 += pairTable8[firstMagnitude * 8 + secondMagnitude] +
                    pairTable8[thirdMagnitude * 8 + fourthMagnitude];

        pairSum13 += pairTable13[firstMagnitude * 13 + secondMagnitude] +
                     pairTable13[thirdMagnitude * 13 + fourthMagnitude];

        pairSum17 += pairTable17[firstMagnitude * 17 + secondMagnitude] +
                     pairTable17[thirdMagnitude * 17 + fourthMagnitude];

        nonzeroCount += static_cast<std::uint32_t>(firstMagnitude != 0);
        nonzeroCount += static_cast<std::uint32_t>(secondMagnitude != 0);
        nonzeroCount += static_cast<std::uint32_t>(thirdMagnitude != 0);
        nonzeroCount += static_cast<std::uint32_t>(fourthMagnitude != 0);
    }

    statistics[1] = 0x1FFFFFFFu;
    statistics[2] = 0x1FFFFFFFu;
    statistics[3] = highHalf(radixSum) + nonzeroCount;
    statistics[4] = (radixSum & 0xFFFFu) + nonzeroCount;
    statistics[5] = highHalf(pairSum9);
    statistics[6] = pairSum9 & 0xFFFFu;
    statistics[7] = highHalf(pairSum8) + nonzeroCount;
    statistics[8] = (pairSum8 & 0xFFFFu) + nonzeroCount;
    statistics[9] = highHalf(pairSum13) + nonzeroCount;
    statistics[10] = (pairSum13 & 0xFFFFu) + nonzeroCount;
    statistics[11] = nonzeroCount + pairSum17;
}

}  // namespace catb::aac::recovered
