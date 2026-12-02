#include "analysis_channel_processing.h"

#include "analysis_primitives.h"
#include "backend_zero_runtime.h"
#include "pam_indexed_scaling.h"

#include "detail/portable_numeric.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
// #include <xmmintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {
namespace {

constexpr std::uint32_t kSamples = 1024;
constexpr std::uint32_t kHistoryBytes = kSamples * sizeof(float) + 1;

std::uint32_t SnapshotBytes(const AnalysisWindowState* state) noexcept
{
    // 445280: use the descriptor's original low-32-bit arithmetic.
    return state->fullTransform.sampleCount * 4u + 1u;
}

std::int32_t SaveHistory(AnalysisWindowState* state,
                         std::uint32_t channelIndex,
                         unsigned char* bytes,
                         std::uint32_t* availableBytes) noexcept
{
    if (*availableBytes < SnapshotBytes(state))
        return -1;
    const std::uint32_t samples = state->fullTransform.sampleCount;
    const std::uint32_t offset = samples * channelIndex;
    std::memmove(bytes, state->history + offset,
                 static_cast<std::uint64_t>(samples) * sizeof(float));
    bytes[static_cast<std::uint64_t>(samples) * sizeof(float)] =
        state->previousShape[channelIndex];
    *availableBytes = SnapshotBytes(state);
    return 0;
}

std::int32_t RestoreHistory(AnalysisWindowState* state,
                            std::uint32_t channelIndex,
                            const unsigned char* bytes,
                            std::uint32_t byteCount) noexcept
{
    if (byteCount != SnapshotBytes(state))
        return -1;
    const std::uint32_t samples = state->fullTransform.sampleCount;
    const std::uint32_t offset = samples * channelIndex;
    std::memmove(state->history + offset, bytes,
                 static_cast<std::uint64_t>(samples) * sizeof(float));
    state->previousShape[channelIndex] =
        bytes[static_cast<std::uint64_t>(samples) * sizeof(float)];
    return 0;
}

void Analyze(AnalysisWindowState* state, std::uint32_t channelIndex,
             std::uint32_t shape, std::uint32_t sequence,
             float* first, float* second, bool separateOutputs,
             const std::int32_t auxiliarySelector)
{
    const auto numerical = MakeUnscaledMidsizeAnalysisNumericalBindings(&auxiliarySelector);
    if (separateOutputs) {
        (void)AnalyzeWindowedDualBuffers(
            state, channelIndex, shape, sequence, first, second,
            NativeAnalysisWindowBindings(), numerical);
    } else {
        (void)AnalyzeWindowedSingleBuffer(
            state, channelIndex, shape, sequence, first,
            NativeAnalysisWindowBindings(), numerical);
    }
}

float ShapeFloat(const std::uint32_t bits) noexcept
{
    float value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

double ShapeDouble(const std::uint64_t bits) noexcept
{
    double value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

float ShapeMaximum(const float first, const float second) noexcept
{
    /* Retained MAXSS operand ordering. */
    return detail::MaxFloat32SecondOnTie(first, second);
}

std::int32_t ShapeAdmission(
    AnalysisInputChannel* const* channels, const std::uint32_t channelCount,
    const std::uint32_t* sequenceCodes) noexcept
{
    if (channels == nullptr || sequenceCodes == nullptr)
        return -8;
    if (channelCount < 1 || channelCount > 2)
        return -6;
    for (std::uint32_t index = 0; index < channelCount; ++index) {
        const auto* const channel = channels[index];
        if (channel == nullptr)
            return -8;
        if (sequenceCodes[index] > 3 ||
            (channel->shapeControl > 1 && channel->shapeControl != 4))
            return -6;
        if (channel->shapeControl == 4 && sequenceCodes[index] != 1 &&
            sequenceCodes[index] != 2 &&
            (channel->transformed == nullptr ||
             channel->alternateTransformed == nullptr))
            return -8;
    }
    return 0;
}

// Source projection of the finite 1024-sample branch in 3E4440.c. The captured
// constants at 180637290..1806372B4 retain their original binary values.
void SelectAutomaticShape(AnalysisInputChannel* const channel) noexcept
{
    constexpr std::uint32_t binCount = kSamples / 4;
    alignas(16) float energies[binCount];
    alignas(16) float envelope[binCount];
    const float* const first = channel->transformed;
    const float* const second = channel->alternateTransformed;
    float peak = ShapeFloat(0xBF800000u);
    for (std::uint32_t bin = 0; bin < binCount; ++bin) {
        const std::uint32_t offset = bin * 2;
        float energy = first[offset] * first[offset];
        energy = energy + second[offset] * second[offset];
        energy = energy + first[offset + 1] * first[offset + 1];
        energy = energy + second[offset + 1] * second[offset + 1];
        energies[bin] = energy;
        peak = ShapeMaximum(energy, peak);
    }

    float ratio = 0.0f;
    if (ShapeFloat(0x461C4000u) <= peak) {
        const float decay = ShapeFloat(0x3F63D70Au);
        envelope[0] = energies[0];
        float carried = energies[0] * decay;
        for (std::uint32_t bin = 1; bin < binCount; ++bin) {
            carried = ShapeMaximum(carried, energies[bin]);
            envelope[bin] = carried;
            carried = carried * decay;
        }
        carried = envelope[binCount - 1] * decay;
        for (std::int32_t bin = static_cast<std::int32_t>(binCount) - 2;
             bin >= 0; --bin) {
            carried = ShapeMaximum(carried, envelope[bin]);
            envelope[bin] = carried;
            carried = carried * decay;
        }
        const float floor = ShapeMaximum(
            peak * ShapeFloat(0x2EDBE6FFu), ShapeFloat(0x41200000u));
        const float lowEnergyFactor = ShapeFloat(0x38D1B717u);
        std::uint32_t activeBins = 1;
        std::uint32_t lowEnergyBins = 0;
        for (std::uint32_t bin = 0; bin < binCount; ++bin) {
            if (floor < envelope[bin]) {
                ++activeBins;
                if (energies[bin] < envelope[bin] * lowEnergyFactor)
                    ++lowEnergyBins;
            }
        }
        ratio = static_cast<float>(lowEnergyBins) /
                static_cast<float>(activeBins);
    }
    const float threshold = ShapeFloat(0x3EDDD97Fu);
    channel->requestedShape = static_cast<std::uint32_t>(threshold < ratio);
    const float difference = ratio - threshold;
    const double wideDifference = static_cast<double>(difference);
    const double absoluteDifference = wideDifference < 0.0
        ? -wideDifference : wideDifference;
    channel->windowFlag = static_cast<std::uint8_t>(
        absoluteDifference <= ShapeDouble(0x3FB99999A0000000ULL));
}

}  // namespace

void AnalyzeInputChannelBuffersSelectorZero(
    AnalysisInputChannel* const* channels,
    std::uint32_t channelCount,
    const std::uint32_t* sequenceCodes,
    const std::uint8_t* channelFlags,
    AnalysisWindowState* primaryAnalysis,
    AnalysisWindowState* secondaryAnalysis,
    std::uint8_t* extraAnalysisUsed, const std::int32_t auxiliarySelector)
{
    // The native caller captures this relation from the first channel before
    // traversing the channel table; it is not reselected for each channel.
    const bool separateOutputs =
        channels[0]->transformed != channels[0]->alternateTransformed;

    alignas(16) float originalSamples[kSamples];
    alignas(16) unsigned char history[kHistoryBytes];
    for (std::uint32_t index = 0; index < channelCount; ++index) {
        AnalysisInputChannel* const channel = channels[index];
        const std::uint32_t sequence = sequenceCodes[index];
        if (sequence == 1)
            channel->currentShape = 0;
        const std::uint32_t shape = channel->currentShape;

        const bool needsExtra = channel->extraAnalysisBank != 0 ||
            sequence == 2 || channel->currentMarkers != 0;
        float* const segmentStorage = channel->segmentInputStorage;
        if (needsExtra) {
            std::memmove(segmentStorage, channel->samples,
                         static_cast<std::size_t>(kSamples) * sizeof(float));
            float* const secondSegment = segmentStorage + kSamples;
            if (channel->extraAnalysisBank == 0) {
                std::uint32_t historyBytes = kHistoryBytes;
                (void)SaveHistory(primaryAnalysis, index, history, &historyBytes);
                Analyze(primaryAnalysis, index, shape, 2, segmentStorage,
                        secondSegment, separateOutputs, auxiliarySelector);
                (void)RestoreHistory(primaryAnalysis, index, history, historyBytes);
                // Actual 4459F0 stores the byte after the history restore.
                primaryAnalysis->previousShape[index] =
                    static_cast<std::uint8_t>(shape);
            } else {
                Analyze(secondaryAnalysis, index, shape, 2, segmentStorage,
                        secondSegment, separateOutputs, auxiliarySelector);
            }

            if (sequence == 2) {
                std::memmove(originalSamples, channel->samples,
                             static_cast<std::size_t>(kSamples) * sizeof(float));
                std::memmove(channel->samples, segmentStorage,
                             static_cast<std::size_t>(kSamples) * sizeof(float));
            }
            // Copyback above precedes this scaling in the native caller.
            (void)ScalePamFloatBufferSelectorZero(
                segmentStorage, 0.5f, segmentStorage,
                static_cast<std::int32_t>((separateOutputs ? 2u : 1u) * kSamples));
        }
        extraAnalysisUsed[index] = static_cast<std::uint8_t>(needsExtra);

        float* const primaryInput = sequence == 2
            ? originalSamples : channel->samples;
        Analyze(primaryAnalysis, index, shape, sequence == 2 ? 0u : sequence,
                primaryInput, channel->alternateTransformed, separateOutputs, auxiliarySelector);
        (void)ScalePamFloatBufferSelectorZero(
            primaryInput, 0.5f, channel->transformed,
            static_cast<std::int32_t>(kSamples));
        if (separateOutputs) {
            (void)ScalePamFloatBufferSelectorZero(
                channel->alternateTransformed, 0.5f,
                channel->alternateTransformed,
                static_cast<std::int32_t>(kSamples));
        }
        if (channelFlags[index] != 0) {
            BackendZeroAnalysisWindowBindings().processRegion(
                channel->samples + 12, static_cast<int>(kSamples - 12));
        }
    }
}

std::int32_t SelectAnalysisWindowShapesSelectorZero(
    AnalysisInputChannel* const* channels,
    const std::uint32_t channelCount,
    const std::uint32_t* sequenceCodes) noexcept
{
    const std::int32_t admission = ShapeAdmission(
        channels, channelCount, sequenceCodes);
    if (admission != 0)
        return admission;
    for (std::uint32_t index = 0; index < channelCount; ++index) {
        auto* const channel = channels[index];
        if (channel->shapeControl != 4) {
            channel->requestedShape = channel->shapeControl;
            channel->windowFlag = 0;
        } else if (sequenceCodes[index] == 1 || sequenceCodes[index] == 2) {
            channel->requestedShape = 0;
            channel->windowFlag = 0;
        } else {
            SelectAutomaticShape(channel);
        }
    }
    return 0;
}

std::int32_t AnalyzeInputChannelBuffersWithShapeSearchSelectorZero(
    AnalysisInputChannel* const* channels,
    const std::uint32_t channelCount,
    const std::uint32_t* sequenceCodes,
    const std::uint8_t* channelFlags,
    AnalysisWindowState* const primaryAnalysis,
    AnalysisWindowState* const secondaryAnalysis,
    std::uint8_t* const extraAnalysisUsed, const std::int32_t auxiliarySelector)
{
    const std::int32_t admission = ShapeAdmission(
        channels, channelCount, sequenceCodes);
    if (admission != 0)
        return admission;
    if (channelFlags == nullptr || extraAnalysisUsed == nullptr ||
        primaryAnalysis == nullptr || primaryAnalysis->history == nullptr ||
        primaryAnalysis->previousShape == nullptr)
        return -8;
    if (primaryAnalysis->fullTransform.sampleCount != kSamples ||
        primaryAnalysis->channelCount < channelCount ||
        primaryAnalysis->historyElements < kSamples * channelCount)
        return -6;
    for (std::uint32_t index = 0; index < channelCount; ++index) {
        const auto* const channel = channels[index];
        if (channel->samples == nullptr || channel->transformed == nullptr ||
            channel->alternateTransformed == nullptr ||
            channel->segmentInputStorage == nullptr ||
            (channel->extraAnalysisBank != 0 && secondaryAnalysis == nullptr))
            return -8;
        if (channel->currentShape > 1)
            return -6;
    }

    alignas(16) float inputSnapshots[2][kSamples];
    alignas(16) unsigned char historySnapshots[2][kHistoryBytes];
    for (std::uint32_t index = 0; index < channelCount; ++index) {
        if (sequenceCodes[index] != 2 && channelFlags[index] == 0) {
            std::memmove(inputSnapshots[index], channels[index]->samples,
                         sizeof(inputSnapshots[index]));
            std::uint32_t historyBytes = kHistoryBytes;
            (void)SaveHistory(primaryAnalysis, index, historySnapshots[index],
                              &historyBytes);
        }
    }

    AnalyzeInputChannelBuffersSelectorZero(
        channels, channelCount, sequenceCodes, channelFlags, primaryAnalysis,
        secondaryAnalysis, extraAnalysisUsed, auxiliarySelector);
    (void)SelectAnalysisWindowShapesSelectorZero(
        channels, channelCount, sequenceCodes);
    bool rerun = false;
    for (std::uint32_t index = 0; index < channelCount; ++index) {
        auto* const channel = channels[index];
        if (channelFlags[index] == 0 && channel->windowFlag == 0) {
            if ((sequenceCodes[index] == 0 || sequenceCodes[index] == 3) &&
                channel->currentShape != channel->requestedShape)
                rerun = true;
            channel->currentShape = channel->requestedShape;
        }
    }
    if (!rerun)
        return 0;

    // As in the parent C body, one changed channel reruns every channel with
    // sequence != 2 and channelFlags == 0, including unchanged shapes and
    // channels whose windowFlag prevented the shape commit above.
    const bool separateOutputs =
        channels[0]->transformed != channels[0]->alternateTransformed;
    for (std::uint32_t index = 0; index < channelCount; ++index) {
        if (sequenceCodes[index] == 2 || channelFlags[index] != 0)
            continue;
        auto* const channel = channels[index];
        std::memmove(channel->samples, inputSnapshots[index],
                     sizeof(inputSnapshots[index]));
        (void)RestoreHistory(primaryAnalysis, index, historySnapshots[index],
                             kHistoryBytes);
        Analyze(primaryAnalysis, index, channel->currentShape,
                sequenceCodes[index], channel->samples,
                channel->alternateTransformed, separateOutputs, auxiliarySelector);
        (void)ScalePamFloatBufferSelectorZero(
            channel->samples, 0.5f, channel->transformed,
            static_cast<std::int32_t>(kSamples));
        if (separateOutputs) {
            (void)ScalePamFloatBufferSelectorZero(
                channel->alternateTransformed, 0.5f,
                channel->alternateTransformed,
                static_cast<std::int32_t>(kSamples));
        }
    }
    return 0;
}

}  // namespace catb::aac::recovered
