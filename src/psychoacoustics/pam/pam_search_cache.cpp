#include "pam_search_cache.h"

#include "pam_scale_control.h"
#include "channel_syntax.h"

#include <array>
#include <cfloat>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include "detail/portable_numeric.h"
// #include <xmmintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {
namespace {

template <typename T>
T Read(const void* base, std::int64_t offset) noexcept
{
    T value;
    std::memcpy(&value, static_cast<const unsigned char*>(base) + offset,
                sizeof(value));
    return value;
}

template <typename T>
void Write(void* base, std::int64_t offset, T value) noexcept
{
    std::memcpy(static_cast<unsigned char*>(base) + offset, &value,
                sizeof(value));
}

std::int64_t CellOffset(std::int32_t row, std::int32_t column) noexcept
{
    return (static_cast<std::int64_t>(row) *
                static_cast<std::int64_t>(kPamSearchCacheRowWords) + column) * 4;
}

std::int32_t SelectedCost(const void* channel, std::int32_t row,
                          const std::int32_t* columns) noexcept
{
    return Read<std::int32_t>(channel, 0x93B0 + CellOffset(row, columns[row]));
}

std::int32_t Wrap(std::uint32_t bits) noexcept
{
    std::int32_t value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

std::int32_t Add(std::int32_t first, std::int32_t second) noexcept
{
    return Wrap(static_cast<std::uint32_t>(first) +
                static_cast<std::uint32_t>(second));
}

std::int32_t Subtract(std::int32_t first, std::int32_t second) noexcept
{
    return Wrap(static_cast<std::uint32_t>(first) -
                static_cast<std::uint32_t>(second));
}

std::int32_t ScorePenalty(const void* channel, std::int32_t row,
                          std::int32_t column, float weight) noexcept
{
    const float base = Read<float>(channel, 0x9380 + CellOffset(row, 0));
    const float score = Read<float>(channel, 0x9380 + CellOffset(row, column));
    // Original 1806374F8 = 0x47C35040. Keep the bias in binary32 before CVTT.
#if FLT_EVAL_METHOD == 0
    float value = base - score;
    value = value * weight;
    value = value + 100000.5f;
#else
    float value = detail::SubtractFloat32(base, score);
    value = detail::MultiplyFloat32(value, weight);
    value = detail::AddFloat32(value, 100000.5f);
#endif
    return detail::TruncateFloatToInt32(value);
}

const std::int32_t* PaddedDeltaLengths() noexcept
{
    static const auto lengths = [] {
        std::array<std::int32_t, 167> result;
        result.fill(0x40000000);
        const auto* const native =
            NativeScaleFactorDeltaTables().bitLengthsAtDeltaZero;
        for (std::int32_t delta = -60; delta <= 60; ++delta)
            result[83 + delta] = native[delta];
        return result;
    }();
    return lengths.data() + 83;
}

template <bool PackedCandidates>
std::int32_t FindPamSearchCandidatePathImpl(
    void* channel, const std::int32_t candidateCount, const float scoreWeight,
    const std::int32_t* baselineScales, const std::int32_t bandCount) noexcept
{
    std::int32_t pathCosts[2][12];
    for (std::int32_t column = candidateCount; column < 12; ++column) {
        pathCosts[0][column] = 0x30000000;
        pathCosts[1][column] = 0x30000000;
    }
    std::int32_t current = 0;
    const std::int32_t baseCost = Read<std::int32_t>(channel, 0x93B0);
    for (std::int32_t column = 0; column < candidateCount; ++column) {
        const std::int32_t cost = Read<std::int32_t>(
            channel, 0x93B0 + CellOffset(0, column));
        pathCosts[current][column] = Add(Subtract(
            Subtract(cost, ScorePenalty(channel, 0, column, scoreWeight)),
            baseCost), 100000);
    }
    const auto* const deltaLengths =
        NativeScaleFactorDeltaTables().bitLengthsAtDeltaZero;
    const std::int32_t* packedLengths = nullptr;
    if constexpr (PackedCandidates)
        packedLengths = PaddedDeltaLengths();
    for (std::int32_t row = 1; row < bandCount; ++row) {
        const std::int32_t next = 1 - current;
        const std::int32_t rowBaseCost = Read<std::int32_t>(
            channel, 0x93B0 + CellOffset(row, 0));
        const std::int64_t baselineDelta =
            static_cast<std::int64_t>(baselineScales[row - 1]) -
            static_cast<std::int64_t>(baselineScales[row]);
        const std::int32_t* transitionLengths = nullptr;
        if constexpr (PackedCandidates) {
            // Beyond +/-71 every one of the twelve predecessors is a sentinel.
            const std::int64_t paddedDelta = baselineDelta < -72 ? -72
                : (baselineDelta > 72 ? 72 : baselineDelta);
            transitionLengths = packedLengths + paddedDelta;
        }
        for (std::int32_t column = 0; column < candidateCount; ++column) {
            std::int32_t best = PackedCandidates ? 0x7fffffff : 0x30000000;
            std::uint8_t predecessor = 0;
            if constexpr (PackedCandidates) {
                const auto* const lengths =
                    transitionLengths - column;
                std::int32_t candidateCosts[12];
                for (std::int32_t prior = 0; prior < 12; ++prior) {
                    const std::int32_t candidate = Add(
                        pathCosts[current][prior], lengths[prior]);
                    candidateCosts[prior] = candidate;
                    if (candidate < best)
                        best = candidate;
                }
                for (std::int32_t prior = 0; prior < 12; ++prior) {
                    if (candidateCosts[prior] == best) {
                        predecessor = static_cast<std::uint8_t>(prior);
                        break;
                    }
                }
            } else {
                for (std::int32_t prior = 0; prior < candidateCount; ++prior) {
                    const std::int64_t delta = baselineDelta + prior - column;
                    if (delta < -60 || delta > 60)
                        continue;
                    const std::int32_t candidate = Add(
                        pathCosts[current][prior], deltaLengths[delta]);
                    if (candidate < best) {
                        best = candidate;
                        predecessor = static_cast<std::uint8_t>(prior);
                    }
                }
            }
            const std::int32_t rowCost = Read<std::int32_t>(
                channel, 0x93B0 + CellOffset(row, column));
            pathCosts[next][column] = Add(Add(
                Subtract(best, ScorePenalty(channel, row, column, scoreWeight)),
                PackedCandidates ? -100000 : 100000), Subtract(rowCost, rowBaseCost));
            Write(channel,
                  0x93E0 + static_cast<std::int64_t>(row) * 108 + column,
                  predecessor);
        }
        current = next;
    }
    std::int32_t best = 0x7FFFFFFF;
    std::int32_t selected = 0;
    for (std::int32_t column = 0; column < candidateCount; ++column) {
        if (pathCosts[current][column] < best) {
            best = pathCosts[current][column];
            selected = column;
        }
    }
    return selected;
}

}  // namespace

void StorePamSearchCacheColumn(
    const float weight, const std::int32_t column, const std::int32_t count,
    const std::uint8_t* keys, const float* sourceScores,
    const std::int32_t* sourceCosts, void* cache) noexcept
{
    for (std::int32_t row = 0; row < count; ++row) {
        const std::uint8_t key = keys[row];
        const float source = sourceScores[key];
        float score = detail::MultiplyFloat32(source, weight);
        if (source < 0.0f) {
            const float denominator = detail::SubtractFloat32(1.0f, score);
            score = detail::DivideFloat32(score, denominator);
        }
        const std::int64_t offset = CellOffset(row, column);
        Write(cache, offset, score);
        // Native MOV copies the cost representation; its C export spelled
        // this load as float, but no floating-point conversion occurs.
        std::uint32_t costBits;
        std::memcpy(&costBits, sourceCosts + key, sizeof(costBits));
        Write(cache, offset + kPamSearchCacheCostWord * 4, costBits);
    }
}

void CopyPamSearchCacheColumn(
    const std::int32_t sourceColumn, const std::int32_t destinationColumn,
    const std::int32_t count, void* cache) noexcept
{
    for (std::int32_t row = 0; row < count; ++row) {
        const std::int64_t source = CellOffset(row, sourceColumn);
        const std::int64_t destination = CellOffset(row, destinationColumn);
        Write(cache, destination, Read<std::uint32_t>(cache, source));
        Write(cache, destination + kPamSearchCacheCostWord * 4,
              Read<std::uint32_t>(cache, source + kPamSearchCacheCostWord * 4));
    }
}

void PropagatePamSearchValueLimits(
    const std::int32_t count, void* channel, std::int32_t* values,
    std::int32_t* changedFlags, const std::int32_t* selectedColumns,
    const std::uint8_t* keys, const std::uint32_t mode,
    const ScalarLogErrorHandler logError)
{
    if (Read<std::int32_t>(channel, 0x6064) <= 0 || count <= 0)
        return;
    std::int32_t firstPositive = 0;
    while (firstPositive < count &&
           SelectedCost(channel, firstPositive, selectedColumns) <= 0)
        ++firstPositive;
    if (firstPositive == count)
        return;

    auto limitFor = [&](const std::int32_t row) {
        return ComputePamValueLimit(
            static_cast<unsigned char*>(channel) + 0x6088,
            static_cast<unsigned char*>(channel) + 0x4420 +
                static_cast<std::size_t>(keys[row]) * 0x28,
            1, mode, logError);
    };
    if (firstPositive > 0) {
        std::int32_t carried = values[firstPositive];
        for (std::int32_t row = firstPositive - 1; row >= 0; --row) {
            const std::int32_t limit = limitFor(row);
            if (limit < carried)
                carried = limit;
            const std::int32_t current = values[row];
            if (current < carried) {
                values[row] = carried;
                changedFlags[row] = 1;
            } else {
                carried = current;
            }
        }
    }
    std::int32_t carried = values[0];
    for (std::int32_t row = 0; row < count; ++row) {
        if (SelectedCost(channel, row, selectedColumns) == 0) {
            const std::int32_t limit = limitFor(row);
            if (limit < carried)
                carried = limit;
            const std::int32_t current = values[row];
            if (current < carried) {
                values[row] = carried;
                changedFlags[row] = 1;
            } else {
                carried = current;
            }
        } else {
            carried = values[row];
        }
    }
}

std::int32_t FindPamSearchCandidatePath(
    void* channel, const std::int32_t candidateCount, const float scoreWeight,
    const std::int32_t* baselineScales, const std::int32_t bandCount,
    const std::int32_t cpuSelector) noexcept
{
    if (cpuSelector > 0)
        return FindPamSearchCandidatePathImpl<true>(channel, candidateCount,
            scoreWeight, baselineScales, bandCount);
    return FindPamSearchCandidatePathImpl<false>(channel, candidateCount,
        scoreWeight, baselineScales, bandCount);
}

std::int32_t FindPamSearchCandidatePathSelectorZero(
    void* channel, const std::int32_t candidateCount, const float scoreWeight,
    const std::int32_t* baselineScales, const std::int32_t bandCount) noexcept
{
    return FindPamSearchCandidatePath(channel, candidateCount, scoreWeight,
                                     baselineScales, bandCount, 0);
}

std::int32_t BacktrackPamSearchCandidatePath(
    const void* channel, const std::int32_t bandCount,
    std::int32_t finalColumn, std::int32_t* values,
    std::int32_t* selectedColumns, std::int32_t* changedFlags) noexcept
{
    std::int32_t zeroColumns = 0;
    for (std::int32_t row = bandCount - 1; row >= 0; --row) {
        if (finalColumn == 0)
            ++zeroColumns;
        else if (finalColumn > 9)
            finalColumn = 9;
        values[row] = Add(values[row], finalColumn);
        selectedColumns[row] = finalColumn;
        changedFlags[row] = 1;
        if (row > 0) {
            finalColumn = Read<std::uint8_t>(
                channel,
                0x93E0 + static_cast<std::int64_t>(row) * 108 + finalColumn);
        }
    }
    return zeroColumns;
}

std::int32_t GeneratePamSearchScaleCandidateSelectorZero(
    void* channel, const std::int32_t candidateCount, const float scoreWeight,
    const std::uint8_t* keys, const std::int32_t keyCount,
    std::int32_t* values, std::int32_t* changedFlags,
    std::int32_t* selectedColumns, const std::uint32_t mode,
    const ScalarLogErrorHandler logError,
    const std::int32_t selectedFinalColumn)
{
    const std::int32_t finalColumn = selectedFinalColumn >= 0
        ? selectedFinalColumn
        : FindPamSearchCandidatePathSelectorZero(
            channel, candidateCount, scoreWeight, values, keyCount);
    const std::int32_t zeroColumns = BacktrackPamSearchCandidatePath(
        channel, keyCount, finalColumn, values, selectedColumns, changedFlags);
    const std::int32_t physicalCount = Wrap(
        Read<std::uint32_t>(channel, 0x6060) *
        Read<std::uint32_t>(channel, 0x56F0));
    for (std::int32_t index = physicalCount - 1; index >= 0; --index)
        Write(channel, 0x6270 + static_cast<std::int64_t>(index) * 4,
              std::int32_t{1});
    PropagatePamSearchValueLimits(
        keyCount, channel, values, changedFlags, selectedColumns, keys, mode,
        logError);
    AdjustPamValueDifferences(
        keyCount, values, changedFlags, channel, keys, mode, logError);
    return zeroColumns;
}

}  // namespace catb::aac::recovered
