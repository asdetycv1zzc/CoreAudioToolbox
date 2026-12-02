#include "pam_band_statistics.h"

#include "channel_syntax.h"
#include "escape_cost.h"
#include "native_tables.h"
#include "detail/pam_storage.h"

#include <cstddef>
#include <cstdint>
#include <cstring>

namespace catb::aac::recovered {
namespace {

constexpr std::uint32_t kUncodedCost = 0x1FFFFFFFu;
constexpr std::int32_t kCodebookLimit = 16;

using RowItem = detail::PamStatisticsRow;
using PairResult = detail::PamStatisticsPair;
using StatisticsContext = detail::PamStatisticsStorage;

static_assert(sizeof(std::int32_t) == 4);
static_assert(sizeof(void*) == 8);
static_assert(sizeof(RowItem) == 0x44);
static_assert(sizeof(PairResult) == 0x10);
static_assert(offsetof(StatisticsContext, rows) == 0x14);
static_assert(offsetof(StatisticsContext, totalValue) == 0x1FF4);
static_assert(offsetof(StatisticsContext, totalCost) == 0x1FF8);
static_assert(offsetof(StatisticsContext, previousTotal) == 0x1FFC);
static_assert(offsetof(StatisticsContext, presenceTotal) == 0x2000);
static_assert(offsetof(StatisticsContext, pairs) == 0x2004);
static_assert(offsetof(StatisticsContext, modeIndexTable) == 0x2788);
static_assert(offsetof(StatisticsContext, mode2IndexTable) == 0x2790);
static_assert(sizeof(StatisticsContext) == 0x2798);

std::int32_t SignedBits(const std::uint32_t bits)
{
    std::int32_t value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

std::int32_t Add32(const std::int32_t first, const std::int32_t second)
{
    return SignedBits(static_cast<std::uint32_t>(first) +
                      static_cast<std::uint32_t>(second));
}

std::int32_t Subtract32(const std::int32_t first, const std::int32_t second)
{
    return SignedBits(static_cast<std::uint32_t>(first) -
                      static_cast<std::uint32_t>(second));
}

std::int32_t Multiply32(const std::int32_t first, const std::int32_t second)
{
    return SignedBits(static_cast<std::uint32_t>(first) *
                      static_cast<std::uint32_t>(second));
}

std::int32_t Magnitude32(const std::int32_t value)
{
    const std::uint32_t bits = static_cast<std::uint32_t>(value);
    const std::uint32_t signMask = 0u - (bits >> 31);
    return SignedBits((bits ^ signMask) - signMask);
}

std::int32_t ArithmeticShiftRight16(const std::uint32_t value)
{
    std::uint32_t shifted = value >> 16;
    if ((value & 0x80000000u) != 0)
        shifted |= 0xFFFF0000u;
    return SignedBits(shifted);
}

std::uint32_t ReadExpandedCostDword(const void* const table,
                                    const std::int64_t byteOffset) noexcept
{
    std::uint32_t value;
    std::memcpy(&value,
                static_cast<const unsigned char*>(table) + byteOffset,
                sizeof(value));
    return value;
}

std::uint32_t MagnitudeBits(const std::int32_t value) noexcept
{
    const std::uint32_t bits = static_cast<std::uint32_t>(value);
    const std::uint32_t signMask = 0u - (bits >> 31);
    return (bits ^ signMask) - signMask;
}

void SelectPackedCodebook(const std::uint32_t packedCost,
                          const std::int32_t firstCodebook,
                          std::uint32_t* const costOut,
                          std::int32_t* const codebookOut)
{
    const std::int32_t highCost = ArithmeticShiftRight16(packedCost);
    const std::uint32_t lowCost = packedCost & 0xFFFFu;
    const bool lowCostWins = static_cast<std::int32_t>(lowCost) < highCost;
    *costOut = lowCostWins ? lowCost : static_cast<std::uint32_t>(highCost);
    *codebookOut = firstCodebook + static_cast<std::int32_t>(lowCostWins);
}

void WritePairRadixAndMagnitudeStatistics(
    const std::int32_t* const values,
    const std::int32_t count,
    std::int32_t* const statistics,
    const QuadStatisticsTableBindings& tables)
{
    std::uint32_t signedRadixCost = 0;
    std::uint32_t magnitude8Cost = 0;
    std::uint32_t magnitude13Cost = 0;
    std::uint32_t magnitude17Cost = 0;
    std::uint32_t nonzeroCount = 0;

    for (std::int64_t position = 0; position < count; position += 2) {
        const std::int32_t first = values[position];
        const std::int32_t second = values[position + 1];
        const std::int32_t firstMagnitude = Magnitude32(first);
        const std::int32_t secondMagnitude = Magnitude32(second);
        const std::int64_t signedIndex = static_cast<std::int64_t>(first) * 9 + second;
        const std::int64_t index8 = static_cast<std::int64_t>(firstMagnitude) * 8 +
                                    secondMagnitude;
        const std::int64_t index13 = static_cast<std::int64_t>(firstMagnitude) * 13 +
                                     secondMagnitude;
        const std::int64_t index17 = static_cast<std::int64_t>(firstMagnitude) * 17 +
                                     secondMagnitude;

        signedRadixCost += tables.pairTable9[signedIndex];
        magnitude8Cost += tables.pairTable8[index8];
        magnitude13Cost += tables.pairTable13[index13];
        magnitude17Cost += tables.pairTable17[index17];
        nonzeroCount += static_cast<std::uint32_t>(firstMagnitude != 0);
        nonzeroCount += static_cast<std::uint32_t>(secondMagnitude != 0);
    }

    statistics[1] = SignedBits(kUncodedCost);
    statistics[2] = SignedBits(kUncodedCost);
    statistics[3] = SignedBits(kUncodedCost);
    statistics[4] = SignedBits(kUncodedCost);
    statistics[5] = ArithmeticShiftRight16(signedRadixCost);
    statistics[6] = static_cast<std::int32_t>(signedRadixCost & 0xFFFFu);
    statistics[7] = SignedBits(ArithmeticShiftRight16(magnitude8Cost) + nonzeroCount);
    statistics[8] = SignedBits((magnitude8Cost & 0xFFFFu) + nonzeroCount);
    statistics[9] = SignedBits(ArithmeticShiftRight16(magnitude13Cost) + nonzeroCount);
    statistics[10] = SignedBits((magnitude13Cost & 0xFFFFu) + nonzeroCount);
    statistics[11] = SignedBits(magnitude17Cost + nonzeroCount);
}

void WritePairMagnitude13And17Statistics(
    const std::int32_t* const values,
    const std::int32_t count,
    std::int32_t* const statistics,
    const QuadStatisticsTableBindings& tables)
{
    std::uint32_t magnitude13Cost = 0;
    std::uint32_t magnitude17Cost = 0;
    std::uint32_t nonzeroCount = 0;

    for (std::int64_t position = 0; position < count; position += 2) {
        const std::int32_t firstMagnitude = Magnitude32(values[position]);
        const std::int32_t secondMagnitude = Magnitude32(values[position + 1]);
        const std::int64_t index13 = static_cast<std::int64_t>(firstMagnitude) * 13 +
                                     secondMagnitude;
        const std::int64_t index17 = static_cast<std::int64_t>(firstMagnitude) * 17 +
                                     secondMagnitude;

        magnitude13Cost += tables.pairTable13[index13];
        magnitude17Cost += tables.pairTable17[index17];
        nonzeroCount += static_cast<std::uint32_t>(firstMagnitude != 0);
        nonzeroCount += static_cast<std::uint32_t>(secondMagnitude != 0);
    }

    statistics[1] = SignedBits(kUncodedCost);
    statistics[2] = SignedBits(kUncodedCost);
    statistics[3] = SignedBits(kUncodedCost);
    statistics[4] = SignedBits(kUncodedCost);
    statistics[5] = SignedBits(kUncodedCost);
    statistics[6] = SignedBits(kUncodedCost);
    statistics[7] = SignedBits(kUncodedCost);
    statistics[8] = SignedBits(kUncodedCost);
    statistics[9] = SignedBits(static_cast<std::uint32_t>(
        ArithmeticShiftRight16(magnitude13Cost)) + nonzeroCount);
    statistics[10] = SignedBits((magnitude13Cost & 0xFFFFu) + nonzeroCount);
    statistics[11] = SignedBits(magnitude17Cost + nonzeroCount);
}

void WritePairMagnitude17Statistics(
    const std::int32_t* const values,
    const std::int32_t count,
    std::int32_t* const statistics,
    const QuadStatisticsTableBindings& tables)
{
    std::uint32_t magnitude17Cost = 0;
    std::uint32_t nonzeroCount = 0;

    for (std::int64_t position = 0; position < count; position += 2) {
        const std::int32_t firstMagnitude = Magnitude32(values[position]);
        const std::int32_t secondMagnitude = Magnitude32(values[position + 1]);
        const std::int64_t index17 = static_cast<std::int64_t>(firstMagnitude) * 17 +
                                     secondMagnitude;

        magnitude17Cost += tables.pairTable17[index17];
        nonzeroCount += static_cast<std::uint32_t>(firstMagnitude != 0);
        nonzeroCount += static_cast<std::uint32_t>(secondMagnitude != 0);
    }

    statistics[11] = SignedBits(magnitude17Cost + nonzeroCount);
    statistics[1] = SignedBits(kUncodedCost);
    statistics[2] = SignedBits(kUncodedCost);
    statistics[3] = SignedBits(kUncodedCost);
    statistics[4] = SignedBits(kUncodedCost);
    statistics[5] = SignedBits(kUncodedCost);
    statistics[6] = SignedBits(kUncodedCost);
    statistics[7] = SignedBits(kUncodedCost);
    statistics[8] = SignedBits(kUncodedCost);
    statistics[9] = SignedBits(kUncodedCost);
    statistics[10] = SignedBits(kUncodedCost);
}

void DispatchModeStatistics(
    const std::int32_t* const values,
    const std::int32_t count,
    const std::int32_t mode,
    std::int32_t* const statistics)
{
    statistics[0] = mode != 0 ? SignedBits(kUncodedCost) : 0;
    const std::int32_t selectedMode = mode < kCodebookLimit ? mode : kCodebookLimit;
    const auto& quadTables = NativeQuadStatisticsTables();

    switch (selectedMode) {
    case 0:
        FillScaledCodebookLengths(
            const_cast<std::int32_t*>(values), count, statistics,
            NativeScaledCodebookLengthTableValues());
        break;
    case 1:
        accumulateCoefficientCostStatistics(
            values, count, reinterpret_cast<std::uint32_t*>(statistics),
            NativeCoefficientCostStatisticsTables());
        break;
    case 2:
        accumulateQuadStatistics(
            values, count, reinterpret_cast<std::uint32_t*>(statistics), quadTables);
        break;
    case 3:
    case 4:
        WritePairRadixAndMagnitudeStatistics(values, count, statistics, quadTables);
        break;
    case 5:
    case 6:
    case 7:
        AccumulatePairTableSums(
            values, count, statistics, NativeAccumulatePairTableSumsTables());
        break;
    case 8:
    case 9:
    case 10:
    case 11:
    case 12:
        WritePairMagnitude13And17Statistics(values, count, statistics, quadTables);
        break;
    case 13:
    case 14:
    case 15:
        WritePairMagnitude17Statistics(values, count, statistics, quadTables);
        break;
    case 16:
        ComputeEscapePairCodebookCost(values, count, statistics);
        break;
    default:
        break;
    }
}

void ComputePairCostAndBestSlot(
    StatisticsContext* const context,
    const std::int32_t* const indexTable,
    const std::int32_t indexA,
    const std::int32_t indexB)
{
    const RowItem* const rowA = context->rows + static_cast<std::int64_t>(indexA);
    const RowItem* const rowB = context->rows + static_cast<std::int64_t>(indexB);
    const std::int32_t tableKey = Add32(rowB->count, rowA->count);
    const std::int32_t tableValue = indexTable[tableKey];
    const std::int32_t pairCost = Subtract32(
        Add32(Add32(rowB->cost, rowB->value), Add32(rowA->cost, rowA->value)),
        tableValue);

    std::int32_t bestCost = 100000;
    std::int32_t bestSlot = -1;
    for (std::int32_t slot = 0; slot < 12; ++slot) {
        const std::int32_t candidate = Add32(rowA->slots[slot], rowB->slots[slot]);
        if (candidate < bestCost) {
            bestCost = candidate;
            bestSlot = slot;
        }
    }

    const std::int32_t gain = Subtract32(pairCost, bestCost);
    PairResult* const result = context->pairs + static_cast<std::int64_t>(indexA);
    result->gain = gain;
    if (gain > 0) {
        result->tableValue = tableValue;
        result->bestSlot = bestSlot;
        result->bestCost = bestCost;
    }
}

void MergeRowGroupsByCostGain(StatisticsContext* const context, const std::int32_t mode)
{
    const std::int32_t* indexTable = nullptr;
    switch (mode) {
    case 0:
    case 1:
    case 3:
        indexTable = context->modeIndexTable;
        break;
    case 2:
        indexTable = context->mode2IndexTable;
        break;
    default:
        break;
    }

    const std::int32_t rowStride = context->groupSize;
    const std::int32_t width = context->bandCount;
    const std::int32_t rowCount = context->divisor;
    std::int32_t& liveCount = context->recordCount;
    context->totalValue = 0;
    context->totalCost = 0;
    liveCount = Multiply32(width, rowCount);
    if (width == 0)
        return;

    std::int32_t base = 0;
    const std::int32_t outerEnd = Multiply32(rowCount, rowStride);
    while (base < outerEnd) {
        RowItem* const row = context->rows + static_cast<std::int64_t>(base);
        for (std::int32_t i = 0; i < width; ++i) {
            RowItem* const item = row + i;
            if (item->cost != SignedBits(kUncodedCost))
                continue;

            std::int32_t bestCost = item->cost;
            std::int32_t bestSlot = item->bestSlot;
            for (std::int32_t slot = 0; slot < 12; ++slot) {
                if (item->slots[slot] < bestCost) {
                    bestCost = item->slots[slot];
                    bestSlot = slot;
                }
            }
            item->cost = bestCost;
            item->bestSlot = bestSlot;
        }

        std::int32_t compared = 0;
        std::int64_t column = 0;
        do {
            compared = Add32(compared, 1);
            std::int64_t next = column + 1;
            if (compared < width) {
                RowItem* const group = row + column;
                RowItem* other = group + 1;
                while (compared < width && group->bestSlot == other->bestSlot) {
                    group->count = Add32(group->count, 1);
                    group->cost = Add32(group->cost, other->cost);
                    liveCount = Subtract32(liveCount, 1);
                    for (std::int32_t slot = 0; slot < 12; ++slot) {
                        const std::int32_t sum = Add32(group->slots[slot], other->slots[slot]);
                        group->slots[slot] = sum < SignedBits(kUncodedCost)
                            ? sum : SignedBits(kUncodedCost);
                    }
                    ++other;
                    ++next;
                    compared = Add32(compared, 1);
                }
            }

            RowItem& groupItem = row[column];
            groupItem.value = indexTable[groupItem.count];
            column = next;
        } while (compared < width);

        std::int32_t accumulated = 0;
        std::int32_t groupCount = row[0].count;
        while (Add32(accumulated, groupCount) < width) {
            const std::int32_t groupStart = Add32(base, accumulated);
            const std::int32_t nextGroup = Add32(groupStart, groupCount);
            ComputePairCostAndBestSlot(context, indexTable, groupStart, nextGroup);

            accumulated = Add32(accumulated, context->rows[groupStart].count);
            groupCount = context->rows[Add32(base, accumulated)].count;
        }

        for (;;) {
            std::int32_t current = row[0].count;
            std::int32_t start = 0;
            std::int32_t bestGain = 0;
            std::int32_t bestIndex = 0;
            std::int32_t previousBest = 0;
            std::int32_t lastPair = -1;

            while (current < width) {
                const std::int32_t pairIndex = Add32(base, start);
                const std::int32_t itemIndex = Add32(base, current);
                const std::int32_t count = context->rows[itemIndex].count;
                const std::int32_t gain = context->pairs[pairIndex].gain;
                start = current;
                if (gain > bestGain) {
                    previousBest = lastPair;
                    bestGain = gain;
                    bestIndex = pairIndex;
                }
                lastPair = pairIndex;
                current = Add32(current, count);
            }

            if (bestGain == 0)
                break;

            RowItem& target = context->rows[bestIndex];
            const std::int32_t targetCount = target.count;
            const std::int32_t otherIndex = Add32(bestIndex, targetCount);
            const std::int32_t mergedCount = Add32(
                context->rows[otherIndex].count, targetCount);

            target.count = mergedCount;
            target.bestSlot = context->pairs[bestIndex].bestSlot;
            target.cost = context->pairs[bestIndex].bestCost;
            target.value = context->pairs[bestIndex].tableValue;
            liveCount = Subtract32(liveCount, 1);

            for (std::int32_t slot = 0; slot < 12; ++slot) {
                const std::int32_t sum = Add32(target.slots[slot],
                                               context->rows[otherIndex].slots[slot]);
                target.slots[slot] = sum < SignedBits(kUncodedCost)
                    ? sum : SignedBits(kUncodedCost);
            }

            if (previousBest != -1)
                ComputePairCostAndBestSlot(context, indexTable, previousBest, bestIndex);

            const std::int32_t end = Add32(target.count, bestIndex);
            if (Subtract32(end, base) < width)
                ComputePairCostAndBestSlot(context, indexTable, bestIndex, end);
        }

        base = Add32(base, rowStride);
    }

    context->totalValue = 0;
    context->totalCost = 0;
    std::int32_t i = 0;
    std::int32_t column = 0;
    std::int32_t rowOffset = 0;
    RowItem* destination = context->rows;
    while (i < liveCount) {
        const std::int32_t source = Add32(column, rowOffset);
        const RowItem* const src = context->rows + static_cast<std::int64_t>(source);

        std::int32_t t0 = src->bestSlot;
        std::int32_t t1 = src->field04;
        std::int32_t t2 = src->count;
        std::int32_t t3 = src->value;
        destination->bestSlot = t0;
        destination->field04 = t1;
        destination->count = t2;
        destination->value = t3;

        t0 = src->cost;
        t1 = src->slots[0];
        t2 = src->slots[1];
        t3 = src->slots[2];
        destination->cost = t0;
        destination->slots[0] = t1;
        destination->slots[1] = t2;
        destination->slots[2] = t3;

        t0 = src->slots[3];
        t1 = src->slots[4];
        t2 = src->slots[5];
        t3 = src->slots[6];
        destination->slots[3] = t0;
        destination->slots[4] = t1;
        destination->slots[5] = t2;
        destination->slots[6] = t3;

        t0 = src->slots[7];
        t1 = src->slots[8];
        t2 = src->slots[9];
        t3 = src->slots[10];
        destination->slots[7] = t0;
        destination->slots[8] = t1;
        destination->slots[9] = t2;
        destination->slots[10] = t3;
        destination->slots[11] = src->slots[11];

        context->totalCost += static_cast<std::uint32_t>(destination->cost);
        context->totalValue += static_cast<std::uint32_t>(destination->value);

        const std::int32_t end = Add32(column, context->rows[source].count);
        if (end == width) {
            rowOffset = Add32(rowOffset, rowStride);
            column = 0;
        } else {
            column = end;
        }

        i = Add32(i, 1);
        ++destination;
    }
}

void AccumulateScaleFactorCosts(
    const std::int32_t* const ordinaryScales,
    const std::int32_t* const specialScales,
    StatisticsContext* const context)
{
    const std::uint64_t zeroTotals = 0;
    std::memcpy(&context->previousTotal, &zeroTotals, sizeof(zeroTotals));

    bool firstOrdinary = true;
    std::int32_t lastOrdinary = 0;
    std::int32_t lastSpecial = 0;
    if (context->recordCount > 0) {
        std::uint64_t remaining = static_cast<std::uint32_t>(context->recordCount);
        RowItem* record = context->rows;

        do {
        if (static_cast<std::uint32_t>(record->bestSlot) - 14u <= 1u) {
            std::int64_t index = record->field04;
            const std::int64_t end = SignedBits(
                static_cast<std::uint32_t>(record->field04) +
                static_cast<std::uint32_t>(record->count));
            if (index < end) {
                std::uint32_t total = context->presenceTotal;
                while (index < end) {
                    const std::int32_t current = specialScales[index];
                    const std::int32_t delta = Subtract32(current, lastSpecial);
                    lastSpecial = specialScales[index];
                    const auto& lengthTables = NativeScaleFactorDeltaTables();
                    total += static_cast<std::uint32_t>(
                        lengthTables.bitLengthsAtDeltaZero[delta]);
                    context->presenceTotal = total;
                    ++index;
                }
            }
        } else if (record->bestSlot != 0) {
            std::int64_t index = record->field04;
            const std::int64_t end = SignedBits(
                static_cast<std::uint32_t>(record->field04) +
                static_cast<std::uint32_t>(record->count));
            if (index < end) {
                std::uint32_t total = context->previousTotal;
                while (index < end) {
                    std::int32_t delta;
                    if (firstOrdinary) {
                        delta = 0;
                        firstOrdinary = false;
                    } else {
                        delta = Subtract32(lastOrdinary, ordinaryScales[index]);
                    }
                    lastOrdinary = ordinaryScales[index];
                    const auto& lengthTables = NativeScaleFactorDeltaTables();
                    total += static_cast<std::uint32_t>(
                        lengthTables.bitLengthsAtDeltaZero[delta]);
                    context->previousTotal = total;
                    ++index;
                }
            }
        }

        ++record;
        --remaining;
        } while (remaining != 0);
    }
}

}  // namespace

void DispatchPamPreferredCodebookCost(
    const void* const expandedCostTable,
    const std::int32_t* const values,
    const std::int32_t count,
    const std::int32_t mode,
    std::uint32_t* const costOut,
    std::int32_t* const codebookOut)
{
    if (mode == 0) {
        *costOut = 0;
        *codebookOut = 0;
        return;
    }

    *costOut = kUncodedCost;
    if (mode < 0)
        return;
    const std::int32_t selectedMode = mode < 16 ? mode : 16;

    if (selectedMode == 1 || selectedMode == 2) {
        const std::int32_t radix = selectedMode == 1 ? 3 : 5;
        const std::int64_t tableBase = selectedMode == 1 ? 0xA0 : 0x624;
        const std::int32_t firstCodebook = selectedMode == 1 ? 1 : 3;
        std::uint32_t packedCost = 0;
        for (std::int32_t index = 0; index < count; index += 4) {
            std::int64_t tableIndex = values[index];
            tableIndex = tableIndex * radix + values[index + 1];
            tableIndex = tableIndex * radix + values[index + 2];
            tableIndex = tableIndex * radix + values[index + 3];
            packedCost += ReadExpandedCostDword(
                expandedCostTable, tableBase + tableIndex * 4);
        }
        SelectPackedCodebook(packedCost, firstCodebook, costOut, codebookOut);
        return;
    }

    if (selectedMode >= 3 && selectedMode <= 12) {
        std::int32_t radix;
        std::int64_t tableBase;
        std::int32_t firstCodebook;
        if (selectedMode <= 4) {
            radix = 9;
            tableBase = 0xBA8;
            firstCodebook = 5;
        } else if (selectedMode <= 7) {
            radix = 15;
            tableBase = 0xE0C;
            firstCodebook = 7;
        } else {
            radix = 25;
            tableBase = 0x14B0;
            firstCodebook = 9;
        }

        std::uint32_t packedCost = 0;
        for (std::int32_t index = 0; index < count; index += 2) {
            const std::int64_t tableIndex =
                static_cast<std::int64_t>(values[index]) * radix + values[index + 1];
            packedCost += ReadExpandedCostDword(
                expandedCostTable, tableBase + tableIndex * 4);
        }
        SelectPackedCodebook(packedCost, firstCodebook, costOut, codebookOut);
        return;
    }

    if ((count & 1) != 0)
        return;

    std::uint32_t cost = 0;
    if (selectedMode <= 15) {
        for (std::int32_t index = 0; index < count; index += 2) {
            const std::int32_t first = values[index];
            const std::int32_t second = values[index + 1];
            const std::int64_t pairIndex =
                static_cast<std::int64_t>(first + 16) * 33 + second;
            cost += ReadExpandedCostDword(
                expandedCostTable, 0x19D4 + pairIndex * 4);
        }
    } else {
        for (std::int32_t index = 0; index < count; index += 2) {
            const std::int32_t first = values[index];
            const std::int32_t second = values[index + 1];
            cost += ReadExpandedCostDword(
                expandedCostTable,
                0x2C7C + static_cast<std::int64_t>(MagnitudeBits(second) >> 4) * 4);
            cost += ReadExpandedCostDword(
                expandedCostTable,
                0x2C7C + static_cast<std::int64_t>(MagnitudeBits(first) >> 4) * 4);

            const std::int32_t clippedFirst = first < -16 ? -16 : first > 16 ? 16 : first;
            const std::int32_t clippedSecond = second < -16 ? -16 : second > 16 ? 16 : second;
            const std::int64_t pairIndex =
                static_cast<std::int64_t>(clippedFirst) * 33 + clippedSecond;
            cost += ReadExpandedCostDword(
                expandedCostTable, 0x2214 + pairIndex * 4);
        }
    }

    *costOut = cost;
    *codebookOut = 11;
}

void PreparePamPreferredBandCostRowsSelectorZero(
    const void* const expandedCostTable,
    const std::int32_t* const quantizedChannel,
    const std::int32_t* const bandDescriptors,
    const std::int32_t searchMode,
    const std::int32_t valueCount,
    const std::int32_t activeBandCount,
    const std::int32_t groupCount,
    void* const outputGroups)
{
    auto* const context = static_cast<StatisticsContext*>(outputGroups);
    // Native 407D30 clears its temporary context, not the caller's rows.
    // Stride-based cache copies still consume rows beyond recordCount.
    context->totalValue = 0;
    context->totalCost = 0;
    context->previousTotal = 0;
    context->presenceTotal = 0;

    const auto descriptorWord = [bandDescriptors](std::int64_t index) {
        std::int32_t value;
        std::memcpy(&value, reinterpret_cast<const unsigned char*>(bandDescriptors) + index * 4,
                    sizeof(value));
        return value;
    };
    const std::int32_t groupSize = valueCount / groupCount;
    context->mode = searchMode;
    context->groupSize = groupSize;
    context->bandCount = activeBandCount;
    context->divisor = groupCount;
    context->recordCount = Multiply32(activeBandCount, groupCount);

    const std::int32_t initialCodebook = searchMode == 2 ? 7 : 9;
    for (std::int32_t group = 0; group < groupCount; ++group) {
        const std::int32_t groupBase = Multiply32(groupSize, group);
        for (std::int32_t band = 0; band < activeBandCount; ++band) {
            const std::int32_t descriptorIndex = Add32(groupBase, band);
            const std::int32_t firstOffset = descriptorWord(descriptorIndex);
            const std::int32_t coefficientCount = descriptorWord(descriptorIndex + 120);
            const std::int32_t secondaryOffset = descriptorWord(descriptorIndex + 240);
            const std::int32_t sampleIndex = Add32(firstOffset, secondaryOffset);
            const std::int32_t sampleMagnitude =
                Magnitude32(quantizedChannel[sampleIndex]);
            const std::int32_t maximumMagnitude =
                sampleMagnitude > 0 ? sampleMagnitude : 0;

            std::uint32_t rawCost = kUncodedCost;
            std::int32_t selectedCodebook = 0;
            DispatchPamPreferredCodebookCost(
                expandedCostTable, quantizedChannel + firstOffset,
                coefficientCount, maximumMagnitude, &rawCost,
                &selectedCodebook);

            RowItem& row = context->rows[
                static_cast<std::size_t>(group) *
                    static_cast<std::size_t>(activeBandCount) +
                static_cast<std::size_t>(band)];
            row.bestSlot = selectedCodebook;
            row.field04 = descriptorIndex;
            row.count = 1;
            row.value = initialCodebook;
            row.cost = SignedBits(rawCost);
            context->totalValue += static_cast<std::uint32_t>(row.value);
            context->totalCost += rawCost;
        }
    }
}

std::uint32_t BuildBandStatisticsAndAccumulateCostTotals(
    const std::int32_t* const T,
    const std::int32_t* const ordinaryScales,
    const std::int32_t* const optionalSpecialScales,
    const std::int32_t* const specialCompanion,
    const std::int32_t mode,
    const std::int32_t valueCount,
    const std::int32_t bandCount,
    const std::int32_t divisor,
    const void* const bandRecords,
    void* const outputGroups)
{
    auto* const context = static_cast<StatisticsContext*>(outputGroups);
    const auto descriptorWord = [bandRecords](std::int64_t index) {
        std::int32_t value;
        std::memcpy(&value, static_cast<const unsigned char*>(bandRecords) + index * 4,
                    sizeof(value));
        return value;
    };

    context->mode = mode;
    context->divisor = divisor;
    const std::int32_t groupSize = valueCount / divisor;
    context->bandCount = bandCount;
    context->groupSize = groupSize;
    const std::int32_t coveredCount = Multiply32(groupSize, divisor);

    if (coveredCount > 0) {
        std::int32_t recordIndex = 0;
        std::int64_t position = 0;
        do {
            if (bandCount > 0) {
                for (std::int32_t i = 0; i < bandCount; ++i) {
                    const std::int64_t elementIndex = position + i;
                    const std::int64_t descriptorIndex =
                        (position + i) * 10;
                    RowItem* const record = context->rows +
                        static_cast<std::int64_t>(recordIndex);

                    record->count = 1;
                    record->field04 = recordIndex;
                    if (optionalSpecialScales == nullptr ||
                        optionalSpecialScales[elementIndex] == (-2147483647 - 1)) {
                        record->cost = SignedBits(kUncodedCost);
                        const std::int32_t amplitudeIndex = Add32(
                            descriptorWord(descriptorIndex), descriptorWord(descriptorIndex + 2));
                        const std::int32_t amplitude = T[amplitudeIndex];
                        const std::int32_t modeMagnitude = Magnitude32(amplitude);
                        DispatchModeStatistics(
                            T + descriptorWord(descriptorIndex),
                            descriptorWord(descriptorIndex + 1), modeMagnitude,
                            record->slots);
                    } else {
                        record->cost = 0;
                        record->bestSlot = specialCompanion[elementIndex] != 1 ? 15 : 14;
                        for (std::int32_t slot = 0; slot < 12; ++slot)
                            record->slots[slot] = SignedBits(kUncodedCost);
                    }

                    recordIndex = Add32(recordIndex, 1);
                }
            }

            const std::int64_t nextPosition = position + groupSize;
            position = nextPosition;
            const std::int32_t writtenBands = bandCount > 0 ? bandCount : 0;
            recordIndex = Add32(recordIndex, Subtract32(groupSize, writtenBands));
        } while (position < coveredCount);
    }

    MergeRowGroupsByCostGain(context, mode);
    if (ordinaryScales != nullptr)
        AccumulateScaleFactorCosts(ordinaryScales, optionalSpecialScales, context);

    return context->presenceTotal + context->previousTotal +
           context->totalCost + context->totalValue;
}

}  // namespace catb::aac::recovered
