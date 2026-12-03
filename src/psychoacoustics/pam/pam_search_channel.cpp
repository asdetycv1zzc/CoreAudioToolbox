#include "pam_search_channel.h"

#include "pam_quantization.h"
#include "pam_band_statistics.h"
#include "pam_channel_preparation.h"
#include "pam_initialization_tables.h"
#include "pam_indexed_scaling.h"
#include "pam_records.h"
#include "pam_row_preparation.h"
#include "pam_search_cache.h"
#include "pam_search_feedback.h"
#include "pam_scale_control.h"
#include "channel_syntax.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include "detail/portable_numeric.h"
// #include <xmmintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {
namespace {

template <typename T>
T Read(const void* base, std::size_t offset) noexcept
{
    T value;
    std::memcpy(&value, static_cast<const unsigned char*>(base) + offset,
                sizeof(value));
    return value;
}

std::int32_t Difference(std::int32_t left, std::int32_t right) noexcept
{
    const std::uint32_t bits = static_cast<std::uint32_t>(left) -
                               static_cast<std::uint32_t>(right);
    std::int32_t value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

bool PreparePamSearchInitialDistortionSelectorZero(
    const void* const expandedOwner, void* const channel)
{
    auto* const channelBytes = static_cast<unsigned char*>(channel);
    ProcessPamIndexedScales(
        Read<std::int32_t>(channel, 0x6060),
        Read<std::int32_t>(channel, 0x56F0),
        Read<std::uint32_t>(channel, 0x6064),
        reinterpret_cast<const std::int32_t*>(channelBytes + 0x56F4),
        channelBytes + 0x3400, channelBytes + 0x2400,
        reinterpret_cast<const std::int32_t*>(channelBytes + 0x6090),
        reinterpret_cast<const std::int32_t*>(channelBytes + 0x6270));

    const int cpuSelector = Read<std::uint32_t>(expandedOwner, 0x340) != 0 ? 0x65 : 0;
    const auto quantization = NativePamScaledBlockBindings(&cpuSelector, nullptr);
    DispatchPamScaledBlock(
        Read<std::int32_t>(channel, 0x6450),
        Read<std::uint32_t>(channel, 0x6054), channelBytes + 0x3400,
        channelBytes, quantization);

    const auto* const reconstructionLookup = reinterpret_cast<const float*>(
        static_cast<const unsigned char*>(expandedOwner) + 0x344);
    if (!ComputePamBandDistortions(
            reinterpret_cast<const float*>(channelBytes + 0x1000),
            reinterpret_cast<const std::uint32_t*>(channelBytes),
            reconstructionLookup, channelBytes + 0x4420,
            Read<std::int32_t>(channel, 0x6450),
            reinterpret_cast<const std::int32_t*>(channelBytes + 0x6090),
            reinterpret_cast<float*>(channelBytes + 0x91A0),
            Read<std::uint32_t>(channel, 0x6064),
            Read<std::uint32_t>(channel, 0x6060),
            Read<std::uint32_t>(channel, 0x56F0), cpuSelector))
        return false;
    return true;
}

template <bool FourLaneSums>
bool ComputePamBandDistortionsImpl(
    const float* originalMagnitudes, const std::uint32_t* quantized,
    const float* reconstructionLookup, const void* bandRecords,
    const std::int32_t scaleAnchor, const std::int32_t* bandScales,
    float* distortions, const std::uint32_t activeColumns,
    const std::uint32_t rowStride, const std::uint32_t rowCount) noexcept
{
    std::uint32_t rowStart = 0;
    std::int32_t lastScale = std::numeric_limits<std::int32_t>::max();
    float factor = 0.0f;
    for (std::uint32_t row = 0; row < rowCount; ++row) {
        const std::uint32_t rowEnd = rowStart + activeColumns;
        for (std::uint32_t band = rowStart; band < rowEnd; ++band) {
            const std::int32_t scale = bandScales[band];
            if (scale != lastScale) {
                lastScale = scale;
                factor = ComputePamQuarterScaleFactor(
                    Difference(scaleAnchor, scale));
            }
            const std::size_t recordOffset = static_cast<std::size_t>(band) * 0x28;
            std::uint32_t position = Read<std::uint32_t>(bandRecords, recordOffset);
            const std::uint32_t end = FourLaneSums
                ? position + Read<std::uint32_t>(bandRecords, recordOffset + 4)
                : Read<std::uint32_t>(bandRecords, recordOffset + 0x28);
            float sum = 0.0f;
            float sum0 = 0.0f;
            float sum1 = 0.0f;
            float sum2 = 0.0f;
            float sum3 = 0.0f;
            do {
                const std::uint32_t index0 = position;
                const std::uint32_t quantized0 = quantized[index0];
                if (quantized0 >= kPamLookupTableFloats)
                    return false;
                const float reconstructed0 = factor * reconstructionLookup[quantized0];
                const float error0 = originalMagnitudes[index0] - reconstructed0;
                const std::uint32_t index1 = position + 1;
                const std::uint32_t quantized1 = quantized[index1];
                if (quantized1 >= kPamLookupTableFloats)
                    return false;
                const float reconstructed1 = factor * reconstructionLookup[quantized1];
                const float error1 = originalMagnitudes[index1] - reconstructed1;
                const std::uint32_t index2 = position + 2;
                const std::uint32_t quantized2 = quantized[index2];
                if (quantized2 >= kPamLookupTableFloats)
                    return false;
                const float reconstructed2 = factor * reconstructionLookup[quantized2];
                const float error2 = originalMagnitudes[index2] - reconstructed2;
                const std::uint32_t index3 = position + 3;
                const std::uint32_t quantized3 = quantized[index3];
                if (quantized3 >= kPamLookupTableFloats)
                    return false;
                const float reconstructed3 = factor * reconstructionLookup[quantized3];
                const float error3 = originalMagnitudes[index3] - reconstructed3;
                if constexpr (FourLaneSums) {
                    // Native 4074A0 keeps four independent rounding chains.
                    sum0 = sum0 + error0 * error0;
                    sum1 = sum1 + error1 * error1;
                    sum2 = sum2 + error2 * error2;
                    sum3 = sum3 + error3 * error3;
                } else {
                    // Native 407290 rounds each four-value group first.
                    float group = error1 * error1 + error0 * error0;
                    group = group + error2 * error2;
                    group = group + error3 * error3;
                    sum = sum + group;
                }
                position += 4;
            } while (position < end);
            if constexpr (FourLaneSums) {
                // 407638..407644 groups the two pairs before the final add.
                const float odd = sum3 + sum1;
                const float even = sum2 + sum0;
                sum = odd + even;
            }
            distortions[band] = sum * Read<float>(bandRecords, recordOffset + 0x20);
        }
        rowStart += rowStride;
    }
    return true;
}

}  // namespace

bool ComputePamBandDistortions(
    const float* originalMagnitudes, const std::uint32_t* quantized,
    const float* reconstructionLookup, const void* bandRecords,
    const std::int32_t scaleAnchor, const std::int32_t* bandScales,
    float* distortions, const std::uint32_t activeColumns,
    const std::uint32_t rowStride, const std::uint32_t rowCount,
    const std::int32_t cpuSelector) noexcept
{
    if (cpuSelector > 0)
        return ComputePamBandDistortionsImpl<true>(originalMagnitudes, quantized,
            reconstructionLookup, bandRecords, scaleAnchor, bandScales,
            distortions, activeColumns, rowStride, rowCount);
    return ComputePamBandDistortionsImpl<false>(originalMagnitudes, quantized,
        reconstructionLookup, bandRecords, scaleAnchor, bandScales,
        distortions, activeColumns, rowStride, rowCount);
}

bool ComputePamBandDistortionsSelectorZero(
    const float* originalMagnitudes, const std::uint32_t* quantized,
    const float* reconstructionLookup, const void* bandRecords,
    const std::int32_t scaleAnchor, const std::int32_t* bandScales,
    float* distortions, const std::uint32_t activeColumns,
    const std::uint32_t rowStride, const std::uint32_t rowCount) noexcept
{
    return ComputePamBandDistortions(originalMagnitudes, quantized,
        reconstructionLookup, bandRecords, scaleAnchor, bandScales, distortions,
        activeColumns, rowStride, rowCount, 0);
}

bool RecomputePamSearchChannelSelectorZero(
    const void* const expandedOwner, void* const channel,
    float* const outputScores, std::int32_t* const outputCosts)
{
    auto* const channelBytes = static_cast<unsigned char*>(channel);
    const void* const expandedCostTable = Read<void*>(expandedOwner, 0x330);
    const int cpuSelector = Read<std::uint32_t>(expandedOwner, 0x340) != 0 ? 0x65 : 0;
    const auto quantization = NativePamScaledBlockBindings(&cpuSelector, nullptr);
    DispatchPamScaledBlock(
        Read<std::int32_t>(channel, 0x6450),
        Read<std::uint32_t>(channel, 0x6054), channelBytes + 0x3400,
        channelBytes, quantization);

    const auto* const reconstructionLookup = reinterpret_cast<const float*>(
        static_cast<const unsigned char*>(expandedOwner) + 0x344);
    if (!ComputePamBandDistortions(
            reinterpret_cast<const float*>(channelBytes + 0x1000),
            reinterpret_cast<const std::uint32_t*>(channelBytes),
            reconstructionLookup, channelBytes + 0x4420,
            Read<std::int32_t>(channel, 0x6450),
            reinterpret_cast<const std::int32_t*>(channelBytes + 0x6090),
            reinterpret_cast<float*>(channelBytes + 0x91A0),
            Read<std::uint32_t>(channel, 0x6064),
            Read<std::uint32_t>(channel, 0x6060),
            Read<std::uint32_t>(channel, 0x56F0), cpuSelector))
        return false;

    const std::int32_t seedCount = Read<std::int32_t>(channel, 0x6058);
    ComputePamScaleSeedLogarithms(
        reinterpret_cast<const float*>(channelBytes + 0x91A0), outputScores,
        seedCount);
    for (std::int32_t index = seedCount; index < 120; ++index)
        outputScores[index] = 0.0f;

    PreparePamPreferredBandCostRowsSelectorZero(
        expandedCostTable, reinterpret_cast<const std::int32_t*>(channelBytes),
        reinterpret_cast<const std::int32_t*>(channelBytes + 0x56F4),
        Read<std::int32_t>(channel, 0x56E8),
        Read<std::int32_t>(channel, 0x605C),
        Read<std::int32_t>(channel, 0x6064),
        Read<std::int32_t>(channel, 0x56F0), channelBytes + 0x6A08);

    const std::uint32_t outputCountBits =
        static_cast<std::uint32_t>(Read<std::int32_t>(channel, 0x6060)) *
        static_cast<std::uint32_t>(Read<std::int32_t>(channel, 0x56F0));
    std::int32_t outputCount;
    std::memcpy(&outputCount, &outputCountBits, sizeof(outputCount));
    std::int32_t copied = 0;
    if (outputCount > 0) {
        for (; copied < outputCount; ++copied) {
            outputCosts[copied] = Read<std::int32_t>(
                channelBytes + 0x6A08,
                0x24 + static_cast<std::size_t>(copied) * 0x44);
        }
        if (copied >= 120)
            return true;
    }
    for (; copied < 120; ++copied)
        outputCosts[copied] = 1000;
    return true;
}

void PreparePamSearchCacheBaselineSelectorZero(
    const void* const expandedOwner, void* const channel,
    float* const initialScores, std::int32_t* const initialCosts)
{
    auto* const channelBytes = static_cast<unsigned char*>(channel);
    const void* const expandedCostTable = Read<void*>(expandedOwner, 0x330);

    PreparePamPreferredBandCostRowsSelectorZero(
        expandedCostTable, reinterpret_cast<const std::int32_t*>(channelBytes),
        reinterpret_cast<const std::int32_t*>(channelBytes + 0x56F4),
        Read<std::int32_t>(channel, 0x56E8),
        Read<std::int32_t>(channel, 0x605C),
        Read<std::int32_t>(channel, 0x6064),
        Read<std::int32_t>(channel, 0x56F0), channelBytes + 0x6A08);

    for (std::int32_t index = 0; index < 120; ++index)
        initialCosts[index] = 1000;
    const std::uint32_t outputCountBits =
        static_cast<std::uint32_t>(Read<std::int32_t>(channel, 0x6060)) *
        static_cast<std::uint32_t>(Read<std::int32_t>(channel, 0x56F0));
    std::int32_t outputCount;
    std::memcpy(&outputCount, &outputCountBits, sizeof(outputCount));
    if (outputCount > 0) {
        for (std::int32_t index = 0; index < outputCount; ++index) {
            initialCosts[index] = Read<std::int32_t>(
                channelBytes + 0x6A08,
                0x24 + static_cast<std::size_t>(index) * 0x44);
        }
    }

    const std::int32_t scoreCount = Read<std::int32_t>(channel, 0x6058);
    ComputePamScaleSeedLogarithms(
        reinterpret_cast<const float*>(channelBytes + 0x91A0), initialScores,
        scoreCount);
    for (std::int32_t index = scoreCount; index < 120; ++index)
        initialScores[index] = 0.0f;
}

bool RecomputeAndStorePamSearchCacheColumnSelectorZero(
    const void* const expandedOwner, void* const channel,
    float* const scoreScratch, const float cacheWeight,
    const std::int32_t column, const std::uint8_t* const keys,
    const std::int32_t keyCount)
{
    std::int32_t rawCosts[120];
    if (!RecomputePamSearchChannelSelectorZero(
            expandedOwner, channel, scoreScratch, rawCosts))
        return false;
    StorePamSearchCacheColumn(
        cacheWeight, column, keyCount, keys, scoreScratch, rawCosts,
        static_cast<unsigned char*>(channel) + 0x9380);
    return true;
}

bool PrefillPamSearchAnchorCacheSelectorZero(
    const void* const expandedOwner, void* const channel,
    const float cacheWeight, const std::uint8_t* const keys,
    const std::int32_t keyCount, const float* const initialScores,
    const std::int32_t* const initialCosts, float* const scoreScratch)
{
    auto* const channelBytes = static_cast<unsigned char*>(channel);
    const std::int32_t initialAnchor = Read<std::int32_t>(channel, 0x6450);
    void* const cache = channelBytes + 0x9380;
    StorePamSearchCacheColumn(cacheWeight, 0, keyCount, keys, initialScores,
                              initialCosts, cache);
    for (std::int32_t column = 1; column < 10; ++column) {
        const std::int32_t anchor = Difference(initialAnchor, column);
        std::memcpy(channelBytes + 0x6450, &anchor, sizeof(anchor));
        if (!RecomputeAndStorePamSearchCacheColumnSelectorZero(
                expandedOwner, channel, scoreScratch, cacheWeight, column, keys,
                keyCount)) {
            std::memcpy(channelBytes + 0x6450, &initialAnchor,
                        sizeof(initialAnchor));
            return false;
        }
    }
    std::memcpy(channelBytes + 0x6450, &initialAnchor, sizeof(initialAnchor));
    return true;
}

PamSearchChannelCacheInitialization InitializePamSearchChannelCacheSelectorZero(
    const void* const expandedOwner, void* const channel,
    const float cacheWeight, const std::uint8_t* const keys,
    const std::int32_t keyCount, float* const stableSeedScores,
    const ScalarLogErrorHandler logError)
{
    const std::uint32_t physicalCountBits =
        static_cast<std::uint32_t>(Read<std::int32_t>(channel, 0x6064)) *
        static_cast<std::uint32_t>(Read<std::int32_t>(channel, 0x56F0));
    std::int32_t physicalCount;
    std::memcpy(&physicalCount, &physicalCountBits, sizeof(physicalCount));
    if (physicalCount == 0)
        return {0, false, false, true};

    std::int32_t initialCosts[120];
    PreparePamSearchCacheBaselineSelectorZero(
        expandedOwner, channel, stableSeedScores, initialCosts);
    std::int32_t available = ComputePamSlotBudgetLimit(channel, logError);
    const bool clearPositiveProgress = available < 11;
    if (clearPositiveProgress) {
        auto* const channelBytes = static_cast<unsigned char*>(channel);
        const std::int32_t anchor = Difference(
            Read<std::int32_t>(channel, 0x6450), Difference(available, 10));
        std::memcpy(channelBytes + 0x6450, &anchor, sizeof(anchor));
        available = 10;
    }
    if (!PrefillPamSearchAnchorCacheSelectorZero(
            expandedOwner, channel, cacheWeight, keys, keyCount,
            stableSeedScores, initialCosts, stableSeedScores))
        return {0, false, clearPositiveProgress, false};
    return {available, true, clearPositiveProgress, true};
}

PamSearchAnchorCacheMove ShiftPamSearchAnchorCacheSelectorZero(
    const void* const expandedOwner, void* const channel,
    float* const scoreScratch, const float cacheWeight,
    const std::uint8_t* const keys, const std::int32_t keyCount,
    const std::int32_t oldColumnCount, const std::int32_t newColumnCount,
    const std::int32_t step, const PamSearchCacheDirection direction,
    const ScalarLogErrorHandler logError)
{
    auto* const channelBytes = static_cast<unsigned char*>(channel);
    const std::int32_t oldAnchor = Read<std::int32_t>(channel, 0x6450);
    const std::int32_t cacheRows = Read<std::int32_t>(channel, 0x6058);
    void* const cache = channelBytes + 0x9380;
    if (direction == PamSearchCacheDirection::DecreaseAnchor && step == 0) {
        const bool negativeProgress = AdjustPamExhaustedChannel(
            channel, 4, oldColumnCount, logError) != 0;
        if (!PreparePamSearchInitialDistortionSelectorZero(
                expandedOwner, channel))
            return {oldAnchor, oldColumnCount, false, false, false};
        for (std::int32_t column = 0; column < oldColumnCount; ++column) {
            const std::int32_t trialAnchor = Difference(oldAnchor, column);
            std::memcpy(channelBytes + 0x6450, &trialAnchor,
                        sizeof(trialAnchor));
            if (!RecomputeAndStorePamSearchCacheColumnSelectorZero(
                    expandedOwner, channel, scoreScratch, cacheWeight, column,
                    keys, keyCount)) {
                std::memcpy(channelBytes + 0x6450, &oldAnchor,
                            sizeof(oldAnchor));
                return {oldAnchor, oldColumnCount, false, false, false};
            }
        }
        std::memcpy(channelBytes + 0x6450, &oldAnchor, sizeof(oldAnchor));
        return {oldAnchor, oldColumnCount, true, negativeProgress, true};
    }

    const std::int32_t newAnchor = direction == PamSearchCacheDirection::IncreaseAnchor
        ? Difference(oldAnchor, -step) : Difference(oldAnchor, step);
    if (direction == PamSearchCacheDirection::IncreaseAnchor) {
        const std::int32_t retainedColumns = newColumnCount - step;
        for (std::int32_t source = retainedColumns - 1; source >= 0; --source)
            CopyPamSearchCacheColumn(source, source + step, cacheRows, cache);
        for (std::int32_t column = step - 1; column >= 0; --column) {
            const std::int32_t trialAnchor = Difference(newAnchor, column);
            std::memcpy(channelBytes + 0x6450, &trialAnchor,
                        sizeof(trialAnchor));
            if (!RecomputeAndStorePamSearchCacheColumnSelectorZero(
                    expandedOwner, channel, scoreScratch, cacheWeight, column,
                    keys, keyCount)) {
                std::memcpy(channelBytes + 0x6450, &oldAnchor,
                            sizeof(oldAnchor));
                return {oldAnchor, oldColumnCount, false, false, false};
            }
        }
    } else {
        std::int32_t retainedColumns = oldColumnCount - step;
        if (retainedColumns > newColumnCount)
            retainedColumns = newColumnCount;
        for (std::int32_t destination = 0; destination < retainedColumns;
             ++destination) {
            CopyPamSearchCacheColumn(destination + step, destination,
                                     cacheRows, cache);
        }
        for (std::int32_t column = retainedColumns;
             column < newColumnCount; ++column) {
            const std::int32_t trialAnchor = Difference(newAnchor, column);
            std::memcpy(channelBytes + 0x6450, &trialAnchor,
                        sizeof(trialAnchor));
            if (!RecomputeAndStorePamSearchCacheColumnSelectorZero(
                    expandedOwner, channel, scoreScratch, cacheWeight, column,
                    keys, keyCount)) {
                std::memcpy(channelBytes + 0x6450, &oldAnchor,
                            sizeof(oldAnchor));
                return {oldAnchor, oldColumnCount, false, false, false};
            }
        }
    }

    std::memcpy(channelBytes + 0x6450, &newAnchor, sizeof(newAnchor));
    return {newAnchor, newColumnCount, false, false, true};
}

PamSearchAnchorAction AdvancePamSearchAnchorStageSelectorZero(
    void* const owner, PamSearchBudgetFeedback& feedback,
    PamSearchAnchorChannelState* const channels,
    const std::int32_t channelCount, const float cacheWeight,
    const ScalarLogErrorHandler logError)
{
    std::int32_t currentAnchor = 0;
    std::int32_t initialAnchor = 0;
    bool foundActiveChannel = false;
    for (std::int32_t item = 0; item < channelCount; ++item) {
        const auto& state = channels[item];
        const auto index = static_cast<std::size_t>(state.channelIndex);
        const auto* const channel = Read<const unsigned char*>(
            owner, 0x178 + index * 8);
        const std::uint32_t activeBits =
            static_cast<std::uint32_t>(Read<std::int32_t>(channel, 0x6064)) *
            static_cast<std::uint32_t>(Read<std::int32_t>(channel, 0x56F0));
        std::int32_t activeItems;
        std::memcpy(&activeItems, &activeBits, sizeof(activeItems));
        if (activeItems > 0) {
            currentAnchor = Read<std::int32_t>(channel, 0x6450);
            initialAnchor = state.initialAnchor;
            foundActiveChannel = true;
        }
    }
    if (!foundActiveChannel)
        return PamSearchAnchorAction::EndSearch;

    const PamSearchAnchorAction action = ChoosePamSearchAnchorAction(
        feedback, currentAnchor, initialAnchor);
    if (action == PamSearchAnchorAction::EndSearch)
        return action;

    for (std::int32_t item = 0; item < channelCount; ++item) {
        auto& state = channels[item];
        const auto index = static_cast<std::size_t>(state.channelIndex);
        auto* const channel = Read<unsigned char*>(owner, 0x178 + index * 8);
        const std::uint32_t activeBits =
            static_cast<std::uint32_t>(Read<std::int32_t>(channel, 0x6064)) *
            static_cast<std::uint32_t>(Read<std::int32_t>(channel, 0x56F0));
        std::int32_t activeItems;
        std::memcpy(&activeItems, &activeBits, sizeof(activeItems));
        if (activeItems <= 0)
            continue;

        if (action == PamSearchAnchorAction::IncreaseAnchor) {
            const std::int32_t step = ComputePamSearchPositiveAnchorStep(
                feedback, state.candidateCount);
            const std::int32_t available = Difference(
                state.availableAnchorSteps, -step);
            const std::int32_t columns = available < 11 ? available : 10;
            const PamSearchAnchorCacheMove moved =
                ShiftPamSearchAnchorCacheSelectorZero(
                    owner, channel, state.scoreScratch, cacheWeight, state.keys,
                    state.keyCount, state.candidateCount, columns, step,
                    PamSearchCacheDirection::IncreaseAnchor, logError);
            if (!moved.valid)
                return PamSearchAnchorAction::EvaluationFailure;
            state.availableAnchorSteps = available;
            state.candidateCount = columns;
            state.positiveProgress = available >= 11;
        } else {
            const std::int32_t requestedStep = (feedback.flags & 0x8000u) != 0
                ? 1 : 6;
            std::int32_t step = requestedStep;
            std::int32_t available = state.availableAnchorSteps;
            if (state.candidateCount + requestedStep < available) {
                available = Difference(available, requestedStep);
            } else {
                step = Difference(available, state.candidateCount);
                available = state.candidateCount;
                state.positiveProgress = false;
            }
            const PamSearchAnchorCacheMove moved =
                ShiftPamSearchAnchorCacheSelectorZero(
                    owner, channel, state.scoreScratch, cacheWeight, state.keys,
                    state.keyCount, state.candidateCount,
                    state.candidateCount, step,
                    PamSearchCacheDirection::DecreaseAnchor, logError);
            if (!moved.valid)
                return PamSearchAnchorAction::EvaluationFailure;
            state.availableAnchorSteps = available;
            if (moved.exhausted)
                state.negativeProgress = moved.negativeProgress;
        }
    }
    ResetPamSearchWeightCycle(feedback);
    return action;
}

static PamSearchChannelEvaluation EstimatePamSearchScaleCandidateSelectorZero(
    void* owner, const std::int32_t channelIndex,
    const std::int32_t candidateCount, const float scoreWeight,
    const std::int32_t keyCount, std::int32_t* const finalColumn)
{
    auto* const channel = Read<unsigned char*>(
        owner, 0x178 + static_cast<std::size_t>(channelIndex) * 8);
    std::int32_t specialValues[120];
    std::int32_t values[120];
    PartitionPamRows(channel,
        reinterpret_cast<const std::int32_t*>(channel + 0x6090),
        specialValues, values);
    std::int32_t column = FindPamSearchCandidatePath(
        channel, candidateCount, scoreWeight, values, keyCount,
        Read<std::uint32_t>(owner, 0x340) != 0 ? 0x65 : 0);
    if (finalColumn != nullptr)
        *finalColumn = column;
    std::int32_t zeroColumns = column == 0 ? 1 : 0;
    if (column >= 10)
        column = 9;
    const std::int32_t activeItems = Read<std::int32_t>(channel, 0x6064) *
        Read<std::int32_t>(channel, 0x56F0);
    std::int32_t previousScale = Difference(values[activeItems - 1], -column);
    std::uint32_t cost = 0;
    const auto* const deltaLengths =
        NativeScaleFactorDeltaTables().bitLengthsAtDeltaZero;
    // Native C 3E7AE0's estimate-only branch: walk cached predecessors without
    // materializing spectra or changing channel+6460. Each delta is bounded.
    for (std::int32_t row = keyCount - 1; row > 0; --row) {
        const std::size_t rowOffset = static_cast<std::size_t>(row) * 108;
        cost += Read<std::uint32_t>(channel,
            0x93B0 + rowOffset + static_cast<std::size_t>(column) * 4);
        column = Read<std::int8_t>(channel,
            0x93E0 + rowOffset + static_cast<std::size_t>(column));
        if (column == 0)
            ++zeroColumns;
        else if (column >= 10)
            column = 9;
        std::int32_t scale = Difference(values[row - 1], -column);
        const std::int32_t lower = Difference(previousScale, 60);
        const std::int32_t upper = Difference(previousScale, -60);
        if (scale < lower)
            scale = lower;
        if (scale > upper)
            scale = upper;
        cost += static_cast<std::uint32_t>(
            deltaLengths[Difference(scale, previousScale)]);
        previousScale = scale;
    }
    cost += Read<std::uint32_t>(channel,
        0x93B0 + static_cast<std::size_t>(column) * 4);
    std::int32_t signedCost;
    std::memcpy(&signedCost, &cost, sizeof(signedCost));
    // Captured 1806374DC = 3F88F5C3; this multiplier belongs only to estimates.
    std::uint32_t factorBits = 0x3F88F5C3u;
    float factor;
    std::memcpy(&factor, &factorBits, sizeof(factor));
    const std::int32_t estimatedBits = detail::TruncateFloatToInt32(
        detail::MultiplyFloat32(static_cast<float>(signedCost), factor));
    return {static_cast<std::uint32_t>(estimatedBits), zeroColumns};
}

PamSearchChannelEvaluation EvaluatePamSearchScaleCandidateSelectorZero(
    void* owner, const std::int32_t channelIndex,
    const std::int32_t candidateCount, const float scoreWeight,
    const std::uint8_t* keys, const std::int32_t keyCount,
    const std::uint32_t mode, const ScalarLogErrorHandler logError,
    std::int32_t* const finalColumn, const bool reuseFinalColumn,
    float* const scaledScratch)
{
    auto* const ownerBytes = static_cast<unsigned char*>(owner);
    const auto index = static_cast<std::size_t>(channelIndex);
    auto* const channel = Read<unsigned char*>(owner, 0x178 + index * 8);
    std::int32_t specialValues[120];
    std::int32_t values[120];
    std::int32_t changedFlags[120];
    std::int32_t selectedColumns[120];
    alignas(16) float localBitStage[0x1000 / sizeof(float)];
    float* const bitStage = scaledScratch != nullptr
        ? scaledScratch : localBitStage;
    PartitionPamRows(
        channel, reinterpret_cast<const std::int32_t*>(channel + 0x6090),
        specialValues, values);
    const std::int32_t column = reuseFinalColumn && finalColumn != nullptr
        ? *finalColumn
        : FindPamSearchCandidatePath(
            channel, candidateCount, scoreWeight, values, keyCount,
            Read<std::uint32_t>(owner, 0x340) != 0 ? 0x65 : 0);
    if (finalColumn != nullptr)
        *finalColumn = column;
    const std::int32_t zeroColumns = GeneratePamSearchScaleCandidateSelectorZero(
        channel, candidateCount, scoreWeight, keys, keyCount, values,
        changedFlags, selectedColumns, mode, logError, column);
    MergeAndPadPamRows(channel, specialValues, values, values);
    // The native parent reuses the special-value partition here as well as in
    // the scale merge. It does not synthesize a new special-band flag array.
    MergeAndPadPamRows(channel, specialValues, changedFlags, changedFlags);
    const std::int32_t stride = Read<std::int32_t>(channel, 0x6060);
    const std::int32_t rows = Read<std::int32_t>(channel, 0x56F0);
    const std::int32_t active = Read<std::int32_t>(channel, 0x6064);
    ProcessPamIndexedScales(
        stride, rows, static_cast<std::uint32_t>(active),
        reinterpret_cast<const std::int32_t*>(channel + 0x56F4),
        bitStage, channel + 0x2400, values, changedFlags);
    const int cpuSelector = Read<std::uint32_t>(owner, 0x340) != 0 ? 0x65 : 0;
    const auto quantization = NativePamScaledBlockBindings(&cpuSelector, nullptr);
    DispatchPamScaledBlock(
        Read<std::int32_t>(channel, 0x6450),
        Read<std::uint32_t>(channel, 0x6054), bitStage, channel, quantization);
    const unsigned char* const lengths = ownerBytes + 0x1B8;
    const unsigned char* const specialLengths = ownerBytes + 0x28C;
    std::memcpy(channel + 0x9190, &lengths, sizeof(lengths));
    std::memcpy(channel + 0x9198, &specialLengths, sizeof(specialLengths));
    auto* const signedValues = Read<std::int32_t*>(owner, index * 8);
    ApplyPamSignMultipliers(
        channel + 0x2000, reinterpret_cast<const std::int32_t*>(channel),
        signedValues, Read<std::uint32_t>(channel, 0x6054));
    const auto* const special = Read<std::uint8_t>(channel, 0x6640) != 0
        ? reinterpret_cast<const std::int32_t*>(channel + 0x6644) : nullptr;
    const std::uint32_t bits = BuildBandStatisticsAndAccumulateCostTotals(
        signedValues, values, special,
        reinterpret_cast<const std::int32_t*>(channel + 0x6824),
        Read<std::int32_t>(channel, 0x56E8),
        Read<std::int32_t>(channel, 0x605C), active, rows,
        channel + 0x4420, channel + 0x6A08);
    std::memmove(channel + 0x6460, values,
                 static_cast<std::size_t>(stride) *
                 static_cast<std::size_t>(rows) * sizeof(std::int32_t));
    return {bits, zeroColumns};
}

PamSearchWeightTrialResult EvaluatePamSearchWeightTrialSelectorZero(
    void* const owner, const PamSearchWeightTrialChannel* const channels,
    const std::int32_t channelCount, PamSearchBudgetFeedback& feedback,
    void* const budgetState, const ScalarLogErrorHandler logError,
    std::uint32_t* const channelBits, float* const scaledScratch)
{
    alignas(16) float localBitStage[0x1000 / sizeof(float)];
    float* const bitStage = scaledScratch != nullptr
        ? scaledScratch : localBitStage;
    BeginPamSearchWeightTrial(feedback);
    std::uint32_t totalBits = 0;
    bool anyChannelWithBothProgressFlagsClear = false;
    for (std::int32_t item = 0; item < channelCount; ++item) {
        const auto& input = channels[item];
        const auto index = static_cast<std::size_t>(input.channelIndex);
        auto* const channel = Read<unsigned char*>(
            owner, 0x178 + index * 8);
        if (!input.positiveProgress && !input.negativeProgress)
            anyChannelWithBothProgressFlagsClear = true;
        const std::uint32_t activeBits =
            static_cast<std::uint32_t>(Read<std::int32_t>(channel, 0x6064)) *
            static_cast<std::uint32_t>(Read<std::int32_t>(channel, 0x56F0));
        std::int32_t activeItems;
        std::memcpy(&activeItems, &activeBits, sizeof(activeItems));
        if (activeItems == 0) {
            std::memset(channel + 0x6A08, 0, 0x2798);
            channelBits[input.channelIndex] = 0;
            continue;
        }
        const bool estimateOnly = (feedback.flags & 0x1100u) == 0x1000u;
        const PamSearchChannelEvaluation evaluated = estimateOnly
            ? EstimatePamSearchScaleCandidateSelectorZero(
                owner, input.channelIndex, input.candidateCount,
                feedback.scoreWeight, input.keyCount, input.finalColumn)
            : EvaluatePamSearchScaleCandidateSelectorZero(
                owner, input.channelIndex, input.candidateCount,
                feedback.scoreWeight, input.keys, input.keyCount, input.mode,
                logError, input.finalColumn, (feedback.flags & 0x400u) != 0,
                bitStage);
        if (estimateOnly)
            feedback.flags &= 0xFFFDFFFFu;
        channelBits[input.channelIndex] = evaluated.bitCount;
        totalBits += evaluated.bitCount;
        ObservePamSearchCandidateColumns(feedback, activeItems,
                                         evaluated.zeroColumns);
    }
    std::int32_t signedTotalBits;
    std::memcpy(&signedTotalBits, &totalBits, sizeof(signedTotalBits));
    const bool repeatWeightTrial = AdvancePamSearchBudgetFeedback(
        feedback, budgetState, signedTotalBits,
        anyChannelWithBothProgressFlagsClear);
    return {totalBits, repeatWeightTrial};
}

bool RunPamSearchFeedbackLoopSelectorZero(
    void* const owner, void* const budgetState,
    PamSearchBudgetFeedback& feedback,
    PamSearchAnchorChannelState* const channels,
    const std::int32_t channelCount, const float cacheWeight,
    const ScalarLogErrorHandler logError, std::uint32_t* const channelBits)
{
    std::int32_t channelOrder[2] = {0, 1};
    std::int32_t finalColumns[2] = {};
    // 3E7AE0 local_14B8 / ASM [RBP+FD0] lives across every channel/trial.
    alignas(16) float bitStage[0x1000 / sizeof(float)];
    std::int32_t currentCount = channelCount;
    for (;;) {
        PamSearchWeightTrialChannel trialChannels[2];
        PamSearchAnchorChannelState orderedStates[2];
        for (;;) {
            for (std::int32_t position = 0; position < currentCount; ++position) {
                const std::int32_t channelIndex = channelOrder[position];
                const PamSearchAnchorChannelState* found = nullptr;
                for (std::int32_t candidate = 0; candidate < channelCount;
                     ++candidate) {
                    if (channels[candidate].channelIndex == channelIndex) {
                        found = channels + candidate;
                        break;
                    }
                }
                if (found == nullptr)
                    return false;
                trialChannels[position] = {
                    found->channelIndex, found->candidateCount, found->keys,
                    found->keyCount, found->mode, found->positiveProgress,
                    found->negativeProgress, finalColumns + channelIndex};
            }
            const PamSearchWeightTrialResult trial =
                EvaluatePamSearchWeightTrialSelectorZero(
                    owner, trialChannels, currentCount, feedback, budgetState,
                    logError, channelBits, bitStage);
            if (!trial.repeatWeightTrial)
                break;
        }

        for (std::int32_t position = 0; position < currentCount; ++position) {
            const std::int32_t channelIndex = channelOrder[position];
            const PamSearchAnchorChannelState* found = nullptr;
            for (std::int32_t candidate = 0; candidate < channelCount;
                 ++candidate) {
                if (channels[candidate].channelIndex == channelIndex) {
                    found = channels + candidate;
                    break;
                }
            }
            if (found == nullptr)
                return false;
            orderedStates[position] = *found;
        }
        const PamSearchAnchorAction action =
            AdvancePamSearchAnchorStageSelectorZero(
                owner, feedback, orderedStates, currentCount, cacheWeight,
                logError);
        for (std::int32_t position = 0; position < currentCount; ++position) {
            for (std::int32_t target = 0; target < channelCount; ++target) {
                if (channels[target].channelIndex ==
                    orderedStates[position].channelIndex) {
                    channels[target] = orderedStates[position];
                    break;
                }
            }
        }
        if (action == PamSearchAnchorAction::EvaluationFailure)
            return false;
        if (action != PamSearchAnchorAction::EndSearch)
            continue;

        std::int32_t nextChannelCount = 0;
        std::int32_t nextChannelOrder[2] = {};
        if (TryCommitPamSearchCandidates(
                owner, channelBits, feedback, nextChannelOrder,
                &nextChannelCount))
            return true;
        if (nextChannelCount < 1 || nextChannelCount > channelCount)
            return false;
        currentCount = nextChannelCount;
        for (std::int32_t index = 0; index < currentCount; ++index)
            channelOrder[index] = nextChannelOrder[index];
    }
}

void* RunPamOptimizedSearchSelectorZero(
    void* const owner, void* const* const workTable,
    void* const budgetState, const float initialScoreWeight,
    const float cacheWeight, const ScalarLogErrorHandler logError,
    const EncoderErrorFactory createError)
{
    static constexpr char errorFile[] =
        "d:\\bwa\\c21549c5-e2f3-0\\coreaudiowin-50.3\\srcroot\\source\\audiocodecs\\source\\audiocodecs\\codecs\\mpeg4\\aacencoder\\pam_loopmain.c";
    if (owner == nullptr || workTable == nullptr || budgetState == nullptr)
        return createError(errorFile, 0x41A, nullptr,
                           "invalid procedure parameters");

    const std::int32_t channelCount = Read<std::int32_t>(owner, 0xC0);
    if (channelCount < 1 || channelCount > 2)
        return createError(errorFile, 0x41A, nullptr,
                           "invalid procedure parameters");

    auto* const ownerBytes = static_cast<unsigned char*>(owner);
    const std::uint32_t commonWord = Read<std::uint32_t>(owner, 0x338);
    void* channelPointers[2] = {};
    std::uint8_t keys[2][120] = {};
    std::int32_t keyCounts[2] = {};
    for (std::int32_t index = 0; index < channelCount; ++index) {
        channelPointers[index] = Read<void*>(
            owner, 0x178 + static_cast<std::size_t>(index) * 8);
        InitializePamChannel(
            channelPointers[index], workTable[index],
            Read<std::int32_t>(owner, 0xC4), commonWord, logError,
            Read<std::int32_t>(owner, 0x340));
        const std::int32_t nativeGroupLimit = 0x9B;
        std::memcpy(static_cast<unsigned char*>(channelPointers[index]) + 0x645C,
                    &nativeGroupLimit, sizeof(nativeGroupLimit));
        BuildPamOrdinaryKeys(channelPointers[index], keys[index],
                             keyCounts + index);
    }

    PreparePamScaleAnchors(
        channelCount, reinterpret_cast<void* const*>(ownerBytes + 0x178),
        commonWord, logError);
    ownerBytes[0x33C] = 0;

    // 3E7C70..3E7C99 finishes the initial scales/quantization/distortion
    // pass for every channel before 3E7E4F starts baseline/cache setup.
    for (std::int32_t index = 0; index < channelCount; ++index) {
        if (!PreparePamSearchInitialDistortionSelectorZero(
                owner, channelPointers[index])) {
            return createError(
                errorFile, 0x41A, nullptr,
                "quantized magnitude exceeds the PAM reconstruction table");
        }
    }

    float stableSeedScores[120] = {};
    std::uint32_t initialFlags = 0x1100u;
    PamSearchAnchorChannelState channelStates[2] = {};
    std::uint32_t channelBits[2] = {};
    for (std::int32_t index = 0; index < channelCount; ++index) {
        auto* const channel = channelPointers[index];
        const PamSearchChannelCacheInitialization initialized =
            InitializePamSearchChannelCacheSelectorZero(
                owner, channel, cacheWeight, keys[index], keyCounts[index],
                stableSeedScores, logError);
        if (!initialized.valid) {
            return createError(
                errorFile, 0x41A, nullptr,
                "quantized magnitude exceeds the PAM reconstruction table");
        }
        channelStates[index] = {
            index,
            Read<std::int32_t>(channel, 0x6450),
            initialized.availableAnchorSteps,
            initialized.hasActiveItems ? 10 : 0,
            keys[index],
            keyCounts[index],
            stableSeedScores,
            commonWord,
            !initialized.clearPositiveProgress,
            true};
        initialFlags |= initialized.hasActiveItems ? 0x62000u : 0x10000u;
    }
    initialFlags |= 0xC0000u;
    const PamSearchBudgetBounds bounds =
        ResolvePamSearchBudgetBounds(budgetState, channelCount);
    PamSearchBudgetFeedback feedback = BeginPamSearchBudgetFeedback(
        bounds, initialScoreWeight, initialFlags);
    if (!RunPamSearchFeedbackLoopSelectorZero(
            owner, budgetState, feedback, channelStates, channelCount,
            cacheWeight, logError, channelBits)) {
        return createError(errorFile, 0x41A, nullptr,
                           "invalid procedure parameters");
    }
    return nullptr;
}

}  // namespace catb::aac::recovered
