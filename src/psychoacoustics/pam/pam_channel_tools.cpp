#include "pam_channel_tools.h"

#include "analysis_source_planes.h"
#include "pam_arithmetic.h"
#include "pam_indexed_scaling.h"
#include "pam_stereo_refinement.h"
#include "pam_stereo_selection.h"
#include "psychoacoustic_model.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include "detail/portable_numeric.h"
// #include <immintrin.h>  // Retained CPU-specific dependency.

namespace catb::aac::recovered {
namespace {

constexpr char kToolMainSourceFile[] =
    "d:\\bwa\\c21549c5-e2f3-0\\coreaudiowin-50.3\\srcroot\\source\\audiocodecs\\source\\audiocodecs\\codecs\\mpeg4\\aacencoder\\toolmain.c";
constexpr char kStereoSourceFile[] =
    "d:\\bwa\\c21549c5-e2f3-0\\coreaudiowin-50.3\\srcroot\\source\\audiocodecs\\source\\audiocodecs\\codecs\\mpeg4\\aacencoder\\ms_stereo.c";
constexpr std::size_t kRatioThresholdWords = 32;
constexpr std::size_t kGainTableWords = 31;
constexpr std::size_t kScratchSamples = 288;

constexpr std::uint32_t kRatioThresholdBits[kRatioThresholdWords] = {
    0x3fd744fdu, 0x401837f0u, 0x405744fdu, 0x409837f0u,
    0x40d744fdu, 0x411837f0u, 0x415744fdu, 0x419837f0u,
    0x41d744fdu, 0x421837f0u, 0x425744fdu, 0x429837f0u,
    0x42d744fdu, 0x431837f0u, 0x435744fdu, 0x439837f0u,
    0x43d744fdu, 0x441837f0u, 0x445744fdu, 0x449837f0u,
    0x44d744fdu, 0x451837f0u, 0x455744fdu, 0x459837f0u,
    0x45d744fdu, 0x461837f0u, 0x465744fdu, 0x469837f0u,
    0x46d744fdu, 0x00000000u, 0x00000000u, 0x3f800000u};

constexpr std::uint32_t kGainTableBits[kGainTableWords] = {
    0x3f800000u, 0x3f9837f0u, 0x3fb504f3u, 0x3fd744fdu,
    0x40000000u, 0x401837f0u, 0x403504f3u, 0x405744fdu,
    0x40800000u, 0x409837f0u, 0x40b504f3u, 0x40d744fdu,
    0x41000000u, 0x411837f0u, 0x413504f3u, 0x415744fdu,
    0x41800000u, 0x419837f0u, 0x41b504f3u, 0x41d744fdu,
    0x42000000u, 0x421837f0u, 0x423504f3u, 0x425744fdu,
    0x42800000u, 0x429837f0u, 0x42b504f3u, 0x42d744fdu,
    0x43000000u, 0x431837f0u, 0x433504f3u};

std::uint8_t* byteAddress(void* base, std::int64_t offset) noexcept
{
    return static_cast<std::uint8_t*>(base) + offset;
}

const std::uint8_t* byteAddress(const void* base, std::int64_t offset) noexcept
{
    return static_cast<const std::uint8_t*>(base) + offset;
}

template <typename T>
T readValue(const void* base, std::int64_t offset = 0) noexcept
{
    T value;
    std::memcpy(&value, byteAddress(base, offset), sizeof(value));
    return value;
}

template <typename T>
void writeValue(void* base, std::int64_t offset, const T& value) noexcept
{
    std::memcpy(byteAddress(base, offset), &value, sizeof(value));
}

float floatFromBits(const std::uint32_t bits) noexcept
{
    float value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

float channelConstant(const PamChannelToolStaticData& data,
                      const PamChannelToolFloatConstant which) noexcept
{
    return floatFromBits(data.floatConstantBits[static_cast<std::uint32_t>(which)]);
}

float addFloat(const float first, const float second) noexcept
{
    return detail::AddFloat32(first, second);
}

float subtractFloat(const float first, const float second) noexcept
{
    return detail::SubtractFloat32(first, second);
}

float multiplyFloat(const float first, const float second) noexcept
{
    return detail::MultiplyFloat32(first, second);
}

float divideFloat(const float first, const float second) noexcept
{
    return detail::DivideFloat32(first, second);
}

float minimumFloat(const float first, const float second) noexcept
{
    return detail::MinFloat32SecondOnTie(first, second);
}

float maximumFloat(const float first, const float second) noexcept
{
    return detail::MaxFloat32SecondOnTie(first, second);
}

float squareRootFloat(const float value) noexcept
{
    return detail::SquareRootFloat32(value);
}

std::int64_t signedIndexFromBits(const std::uint32_t bits) noexcept
{
    if (bits <= 0x7fffffffu)
        return static_cast<std::int64_t>(bits);
    return static_cast<std::int64_t>(bits) - 0x100000000ll;
}

std::int64_t linearCellIndex(const std::int32_t row,
                             const std::int32_t stride,
                             const std::int32_t column) noexcept
{
    const std::uint32_t bits = static_cast<std::uint32_t>(row) *
                               static_cast<std::uint32_t>(stride) +
                               static_cast<std::uint32_t>(column);
    return signedIndexFromBits(bits);
}

void* reportPamError(const PamChannelToolBindings& bindings,
                     const char* fileName,
                     const int line,
                     void* error)
{
    if (error == nullptr || bindings.errorReporter == nullptr)
        return error;
    return bindings.errorReporter(fileName, line, nullptr, error);
}

void* makePamError(const PamChannelToolBindings& bindings,
                   const char* fileName,
                   const int line,
                   const char* message)
{
    if (bindings.errorFactory == nullptr)
        return nullptr;
    return bindings.errorFactory(fileName, line, nullptr, "%s", message);
}

bool validStaticData(const PamChannelToolStaticData* data) noexcept
{
    return data != nullptr && data->ratioThresholdBits != nullptr &&
           data->ratioThresholdWordCount >= kRatioThresholdWords &&
           data->gainTableBits != nullptr &&
           data->gainTableWordCount >= kGainTableWords &&
           data->powerDbTables.mantissaOffsetBits != nullptr;
}

void subtractSecondMinusFirst(const float* first,
                              const float* second,
                              float* destination,
                              const std::int32_t count) noexcept
{
    for (std::int32_t index = 0; index < count; ++index) {
        const float firstValue = readValue<float>(first, static_cast<std::int64_t>(index) * 4);
        const float secondValue = readValue<float>(second, static_cast<std::int64_t>(index) * 4);
        writeValue<float>(destination, static_cast<std::int64_t>(index) * 4,
                          subtractFloat(secondValue, firstValue));
    }
}

void markMappedBands(std::uint8_t* mask,
                     const std::uint8_t* mapping,
                     const void* channel,
                     const void* rowBaseChannel,
                     const std::uint8_t flag)
{
    if (mapping == nullptr || readValue<std::uint8_t>(mapping) != 1)
        return;

    const std::int32_t rowCount = readValue<std::int32_t>(channel, 0x5d4);
    const std::int32_t stride = readValue<std::int32_t>(channel, 0x5cc);
    std::int32_t rowBase = 0;
    for (std::int32_t row = 0; row < rowCount; ++row) {
        const std::int32_t rowHeight = readValue<std::int32_t>(
            channel, 0x5d8 + static_cast<std::int64_t>(row) * 4);
        for (std::int32_t depth = 0; depth < rowHeight; ++depth) {
            const std::int32_t mappedRow = rowBase + depth;
            const std::int64_t mapRowOffset = 0x14ll +
                static_cast<std::int64_t>(mappedRow) * 0xe0ll;
            const std::int32_t runCount = readValue<std::int32_t>(mapping, mapRowOffset);
            for (std::int32_t run = 0; run < runCount; ++run) {
                const std::int64_t runOffset = mapRowOffset + 8ll +
                                               static_cast<std::int64_t>(run) * 0x30ll;
                const std::int32_t begin = readValue<std::int32_t>(mapping, runOffset);
                const std::int32_t end = readValue<std::int32_t>(mapping, runOffset + 4);
                for (std::int32_t position = begin; position < end; ++position) {
                    const std::int64_t index = linearCellIndex(mappedRow, stride, position);
                    const std::uint8_t oldValue = readValue<std::uint8_t>(mask, index);
                    writeValue<std::uint8_t>(mask, index,
                                             static_cast<std::uint8_t>(oldValue | flag));
                }
            }
        }
        rowBase += readValue<std::int32_t>(
            rowBaseChannel, 0x5d8 + static_cast<std::int64_t>(row) * 4);
    }
}

void mergeMappedBandRows(std::uint8_t* mask, const void* channel)
{
    const std::int32_t rowCount = readValue<std::int32_t>(channel, 0x5d4);
    const std::int32_t stride = readValue<std::int32_t>(channel, 0x5cc);
    std::int32_t rowBase = 0;
    for (std::int32_t row = 0; row < rowCount; ++row) {
        const std::int32_t rowHeight = readValue<std::int32_t>(
            channel, 0x5d8 + static_cast<std::int64_t>(row) * 4);
        for (std::int32_t column = 0; column < stride; ++column) {
            const std::int64_t firstIndex = linearCellIndex(rowBase, stride, column);
            std::uint8_t merged = readValue<std::uint8_t>(mask, firstIndex);
            for (std::int32_t depth = 1; depth < rowHeight; ++depth) {
                const std::uint8_t next = readValue<std::uint8_t>(
                    mask, linearCellIndex(rowBase + depth, stride, column));
                if (merged == 0) {
                    merged = next;
                } else if (merged == 3 && (next == 1 || next == 2)) {
                    merged = next;
                }
            }
            const std::int64_t outputIndex = linearCellIndex(row, stride, column);
            writeValue<std::uint8_t>(mask, outputIndex, merged);
        }
        rowBase += rowHeight;
    }
}

void* processSpecialValueProducer(void* context,
                                  void* inputData,
                                  void* outputData,
                                  const PamChannelToolStaticData& data)
{
    // The observed Win64 QAAC call chain places FUN_18040F5E0's scratch
    // (RBP - 0x40) at 16 modulo 32. Backend-six mode-one sums use the
    // source address to choose their prefix, so this layout affects rounding.
    alignas(32) float scratchStorage[kScratchSamples + 4];
    float* const scratch = scratchStorage + 4;
    const std::int32_t inputRowCount = readValue<std::int32_t>(inputData, 0x5d4);
    const std::int32_t columnCount = readValue<std::int32_t>(inputData, 0x5d0);
    const std::int32_t inputStride = readValue<std::int32_t>(inputData, 0x5cc);
    const std::int32_t windowMode = readValue<std::int32_t>(inputData, 0x5c0);

    const std::uint32_t initialValue = readValue<std::uint32_t>(context, 0x1328);
    const std::int32_t previousMode = static_cast<std::int32_t>(initialValue);

    const float* const* inputPlanePointers =
        readValue<const float* const*>(inputData, 0x9c0);
    const float* const inputPlaneIdentity = inputPlanePointers[0];
    const float* const inputPlaneIdentity1 = inputPlanePointers[1];
    const bool hasSecondPlane = inputPlaneIdentity != inputPlaneIdentity1;

    float* const floorValues = readValue<float*>(context,
        windowMode == 2 ? 0x1788 : 0x1780);
    if (windowMode != 2) {
        for (std::int32_t row = 0; row < columnCount; ++row) {
            const std::uint32_t value = readValue<std::uint32_t>(
                context, 0x132c + static_cast<std::int64_t>(row) * 4);
            writeValue<std::uint32_t>(context,
                0x150c + static_cast<std::int64_t>(row) * 4, value);
        }
    }

    std::uint8_t* oldMask = readValue<std::uint8_t*>(context, 0x29f0);
    std::uint8_t* newMask = readValue<std::uint8_t*>(context, 0x29f8);
    writeValue<std::uint8_t*>(context, 0x29f0, newMask);
    writeValue<std::uint8_t*>(context, 0x29f8, oldMask);
    std::memset(newMask, 0, 0x78);

    const std::uint8_t* inputMap = readValue<const std::uint8_t*>(inputData, 0xbc0);
    if (inputMap != nullptr) {
        markMappedBands(newMask, inputMap, inputData, inputData, 1);
        const std::uint8_t* outputMap = readValue<const std::uint8_t*>(outputData, 0xbc0);
        markMappedBands(newMask, outputMap, outputData, inputData, 2);
    }
    mergeMappedBandRows(newMask, inputData);

    std::int32_t accumulatedRows = 0;
    std::int32_t cursor = 0;
    const float minimumSentinel = channelConstant(data, PamChannelToolFloatConstant::MinimumSentinel);
    const float boostThreshold = channelConstant(data, PamChannelToolFloatConstant::BoostThreshold);
    const float boostMultiplier = channelConstant(data, PamChannelToolFloatConstant::BoostMultiplier);
    const float scalarEpsilon = channelConstant(data, PamChannelToolFloatConstant::ScalarEpsilon);
    const float ratioEpsilon = channelConstant(data, PamChannelToolFloatConstant::RatioEpsilon);
    const float ratioFloor = channelConstant(data, PamChannelToolFloatConstant::RatioFloor);
    const float ratioLowerBound = channelConstant(data, PamChannelToolFloatConstant::RatioLowerBound);
    const float ratioCeiling = channelConstant(data, PamChannelToolFloatConstant::RatioCeiling);
    const float ratioStepFloor = channelConstant(data, PamChannelToolFloatConstant::RatioStepFloor);
    const float normalizationEpsilon = channelConstant(data, PamChannelToolFloatConstant::NormalizationEpsilon);
    const float blockFloorScale = channelConstant(data, PamChannelToolFloatConstant::BlockFloorScale);
    const float decibelOffset = channelConstant(data, PamChannelToolFloatConstant::DecibelOffset);
    const float outputLevelOffset = channelConstant(data, PamChannelToolFloatConstant::OutputLevelOffset);
    const float alternateLevelScale = channelConstant(data, PamChannelToolFloatConstant::AlternateLevelScale);
    const float defaultLevelScale = channelConstant(data, PamChannelToolFloatConstant::DefaultLevelScale);
    const float powerScale = channelConstant(data, PamChannelToolFloatConstant::PowerScale);
    const float powerCap = channelConstant(data, PamChannelToolFloatConstant::PowerCap);
    const float holdScale = channelConstant(data, PamChannelToolFloatConstant::HoldScale);
    const float holdDecay = channelConstant(data, PamChannelToolFloatConstant::HoldDecay);

    for (std::int32_t row = 0; row < inputRowCount; ++row) {
        const std::int32_t rowHeight = readValue<std::int32_t>(
            inputData, 0x5d8 + static_cast<std::int64_t>(row) * 4);
        if (row == 0 && previousMode != 2 && windowMode == 2) {
            const std::int32_t bandCount = readValue<std::int32_t>(context, 0x2718);
            const std::uint16_t* bandIds = reinterpret_cast<const std::uint16_t*>(
                byteAddress(context, 0x26b0));
            std::int32_t bandIndex = 0;
            while (bandIndex < bandCount) {
                const std::uint16_t band = bandIds[bandIndex];
                float maximum = minimumSentinel;
                do {
                    maximum = maximumFloat(
                        readValue<float>(context, 0x23c4 +
                            static_cast<std::int64_t>(bandIndex) * 4), maximum);
                    ++bandIndex;
                } while (bandIndex < bandCount && band == bandIds[bandIndex]);
                writeValue<float>(context, 0x2494 + static_cast<std::int64_t>(band) * 4,
                                  maximum);
            }
        }

        float* floorPointer = floorValues;
        const std::int32_t rowColumnCount = readValue<std::int32_t>(inputData, 0x5d0);
        for (std::int32_t column = 0; column < readValue<std::int32_t>(inputData, 0x5d0); ++column) {
            const std::int64_t cell = linearCellIndex(row, inputStride, column);
            const std::int32_t sampleCount = readValue<std::int32_t>(
                inputData, 0x5f8 + cell * 4);
            const std::int32_t sampleStart = readValue<std::int32_t>(
                inputData, 0x7d8 + cell * 4);
            const std::int32_t position = (sampleStart - cursor) / rowHeight;
            const std::int32_t length = sampleCount / rowHeight;
            float inputTotal = 0.0f;
            float outputTotal = 0.0f;
            float combinedSquareTotal = 0.0f;
            float transitionSquareTotal = 0.0f;
            bool boosted = false;

            for (std::int32_t depth = 0; depth < rowHeight; ++depth) {
                const std::int32_t sampleRow = accumulatedRows + depth;
                const float* inputBase;
                const float* outputBase;
                const float* const* inputChannels;
                const float* const* outputChannels;
                if (windowMode == 2) {
                    const float* const* inputBuffers = readValue<const float* const*>(inputData, 0x10);
                    const float* const* outputBuffers = readValue<const float* const*>(outputData, 0x10);
                    const std::uint8_t* inputChannelPairs =
                        readValue<const std::uint8_t*>(inputData, 0x9c8);
                    const std::uint8_t* outputChannelPairs =
                        readValue<const std::uint8_t*>(outputData, 0x9c8);
                    inputBase = inputBuffers[sampleRow];
                    outputBase = outputBuffers[sampleRow];
                    inputChannels = reinterpret_cast<const float* const*>(
                        inputChannelPairs + static_cast<std::int64_t>(sampleRow) * 16);
                    outputChannels = reinterpret_cast<const float* const*>(
                        outputChannelPairs + static_cast<std::int64_t>(sampleRow) * 16);
                } else {
                    inputBase = readValue<const float*>(inputData, 8);
                    outputBase = readValue<const float*>(outputData, 8);
                    inputChannels = readValue<const float* const*>(inputData, 0x9c0);
                    outputChannels = readValue<const float* const*>(outputData, 0x9c0);
                }

                float partial = 0.0f;
                (void)SumPsychoacousticFloatRange(
                    inputBase + position, static_cast<std::uint32_t>(length), &partial);
                inputTotal = addFloat(inputTotal, partial);
                partial = 0.0f;
                (void)SumPsychoacousticFloatRange(
                    outputBase + position, static_cast<std::uint32_t>(length), &partial);
                outputTotal = addFloat(outputTotal, partial);

                (void)AddPamFloatBuffersSelectorZero(
                    inputChannels[0] + position, outputChannels[0] + position,
                    scratch, length);
                (void)SquarePamFloatBufferSelectorZero(scratch, scratch, length);
                partial = 0.0f;
                (void)SumPsychoacousticFloatRange(
                    scratch, static_cast<std::uint32_t>(length), &partial);
                combinedSquareTotal = addFloat(combinedSquareTotal, partial);

                subtractSecondMinusFirst(inputChannels[0] + position,
                                         outputChannels[0] + position, scratch, length);
                (void)SquarePamFloatBufferSelectorZero(scratch, scratch, length);
                partial = 0.0f;
                (void)SumPsychoacousticFloatRange(
                    scratch, static_cast<std::uint32_t>(length), &partial);
                transitionSquareTotal = addFloat(transitionSquareTotal, partial);

                if (hasSecondPlane) {
                    (void)AddPamFloatBuffersSelectorZero(
                        inputChannels[1] + position, outputChannels[1] + position,
                        scratch, length);
                    (void)SquarePamFloatBufferSelectorZero(scratch, scratch, length);
                    partial = 0.0f;
                    (void)SumPsychoacousticFloatRange(
                        scratch, static_cast<std::uint32_t>(length), &partial);
                    combinedSquareTotal = addFloat(combinedSquareTotal, partial);

                    subtractSecondMinusFirst(inputChannels[1] + position,
                                             outputChannels[1] + position,
                                             scratch, length);
                    (void)SquarePamFloatBufferSelectorZero(scratch, scratch, length);
                    partial = 0.0f;
                    (void)SumPsychoacousticFloatRange(
                        scratch, static_cast<std::uint32_t>(length), &partial);
                    transitionSquareTotal = addFloat(transitionSquareTotal, partial);
                }
            }

            if (combinedSquareTotal < transitionSquareTotal &&
                combinedSquareTotal < multiplyFloat(transitionSquareTotal, boostThreshold)) {
                combinedSquareTotal = 0.0f;
                boosted = true;
                for (std::int32_t depth = 0; depth < rowHeight; ++depth) {
                    const std::int32_t sampleRow = accumulatedRows + depth;
                    const float* const* inputChannels;
                    const float* const* outputChannels;
                    if (windowMode == 2) {
                        const std::uint8_t* inputChannelPairs =
                            readValue<const std::uint8_t*>(inputData, 0x9c8);
                        const std::uint8_t* outputChannelPairs =
                            readValue<const std::uint8_t*>(outputData, 0x9c8);
                        inputChannels = reinterpret_cast<const float* const*>(
                            inputChannelPairs + static_cast<std::int64_t>(sampleRow) * 16);
                        outputChannels = reinterpret_cast<const float* const*>(
                            outputChannelPairs + static_cast<std::int64_t>(sampleRow) * 16);
                    } else {
                        inputChannels = readValue<const float* const*>(inputData, 0x9c0);
                        outputChannels = readValue<const float* const*>(outputData, 0x9c0);
                    }
                    for (std::int32_t plane = 0; plane < (hasSecondPlane ? 2 : 1); ++plane) {
                        (void)ScalePamFloatBufferSelectorZero(
                            inputChannels[plane] + position, boostMultiplier, scratch, length);
                        (void)AddPamFloatBuffersSelectorZero(
                            scratch, outputChannels[plane] + position, scratch, length);
                        (void)SquarePamFloatBufferSelectorZero(scratch, scratch, length);
                        float partial = 0.0f;
                        (void)SumPsychoacousticFloatRange(
                            scratch, static_cast<std::uint32_t>(length), &partial);
                        combinedSquareTotal = addFloat(combinedSquareTotal, partial);
                    }
                }
            }

            writeValue<std::uint8_t>(context, 0x19ec + cell, 0);
            if (!hasSecondPlane)
                combinedSquareTotal = addFloat(combinedSquareTotal, combinedSquareTotal);

            const float ratio = divideFloat(
                addFloat(inputTotal, ratioEpsilon), addFloat(outputTotal, ratioEpsilon));
            std::int32_t level = 0;
            if (ratio > ratioFloor) {
                if (ratio > ratioCeiling) {
                    level = 30;
                } else {
                    level = 1;
                    if (ratio > ratioStepFloor) {
                        std::size_t thresholdIndex = 0;
                        do {
                            ++level;
                            ++thresholdIndex;
                        } while (thresholdIndex < data.ratioThresholdWordCount &&
                                 floatFromBits(data.ratioThresholdBits[thresholdIndex]) <= ratio &&
                                 ratio != floatFromBits(data.ratioThresholdBits[thresholdIndex]));
                    }
                }
            } else if (ratio < ratioLowerBound) {
                const float reciprocal = divideFloat(scalarEpsilon, ratio);
                if (reciprocal > ratioCeiling) {
                    level = -30;
                } else {
                    level = 1;
                    std::size_t thresholdIndex = 0;
                    if (reciprocal > ratioStepFloor) {
                        do {
                            ++level;
                            ++thresholdIndex;
                        } while (thresholdIndex < data.ratioThresholdWordCount &&
                                 floatFromBits(data.ratioThresholdBits[thresholdIndex]) <= reciprocal &&
                                 reciprocal != floatFromBits(data.ratioThresholdBits[thresholdIndex]));
                    }
                    level = -level;
                }
            }
            writeValue<std::int32_t>(context, 0x1a64 + cell * 4, level);

            const std::uint32_t gainIndex = static_cast<std::uint32_t>(level < 0 ? -level : level);
            float gain = floatFromBits(data.gainTableBits[gainIndex]);
            if (level > 0)
                gain = divideFloat(scalarEpsilon, gain);
            writeValue<float>(context, 0x24d0 + cell * 4, gain);

            const float normalizerDenominator = multiplyFloat(
                addFloat(multiplyFloat(gain, gain), scalarEpsilon),
                addFloat(combinedSquareTotal, normalizationEpsilon));
            const float normalizer = squareRootFloat(divideFloat(
                addFloat(inputTotal, outputTotal), normalizerDenominator));
            writeValue<float>(context, 0x1c44 + cell * 4, normalizer);
            writeValue<std::uint32_t>(context, 0x132c + cell * 4, 0);

            const float* inputSamples = readValue<const float*>(inputData, 0);
            const float* outputSamples = readValue<const float*>(outputData, 0);
            const float* blockInput = inputSamples + sampleStart;
            const float* blockOutput = outputSamples + sampleStart;
            if (boosted) {
                (void)ScalePamFloatBufferSelectorZero(
                    blockInput, boostMultiplier, scratch, sampleCount);
                blockInput = scratch;
            }
            (void)AddPamFloatBuffersSelectorZero(
                blockInput, blockOutput, scratch, sampleCount);
            float* const contextBlock = reinterpret_cast<float*>(
                byteAddress(context, static_cast<std::int64_t>(sampleStart) * 4));
            (void)ScalePamFloatBufferSelectorZero(scratch, normalizer,
                                                 contextBlock, sampleCount);
            (void)SquarePamFloatBufferSelectorZero(contextBlock, scratch, sampleCount);
            float blockMetric = 0.0f;
            (void)SumPsychoacousticFloatRange(
                scratch, static_cast<std::uint32_t>(sampleCount), &blockMetric);
            blockMetric = divideFloat(blockMetric, static_cast<float>(rowHeight));
            writeValue<float>(context, 0x132c + cell * 4, blockMetric);

            const float inputLevel = readValue<float>(inputData, 0x1f8 + cell * 4);
            const float outputLevel = readValue<float>(outputData, 0x1f8 + cell * 4);
            const float inputBase = readValue<float>(inputData, 0x18 + cell * 4);
            const float outputBase = readValue<float>(outputData, 0x18 + cell * 4);
            const float inputGain = divideFloat(inputLevel, addFloat(inputBase, scalarEpsilon));
            const float outputGain = divideFloat(outputLevel, addFloat(outputBase, scalarEpsilon));
            const float commonGain = minimumFloat(inputGain, outputGain);
            float blockFloor = multiplyFloat(
                multiplyFloat(blockMetric, commonGain), blockFloorScale);
            writeValue<float>(context, 0x1000 + cell * 4, blockFloor);
            if (readValue<float>(floorPointer, 0) > blockFloor) {
                blockFloor = readValue<float>(floorPointer, 0);
                writeValue<float>(context, 0x1000 + cell * 4, blockFloor);
            }

            // Native reloads the original input here (1804100e1..1804100f6).
            // The boosted candidate's blockInput aliases the overwritten scratch.
            subtractSecondMinusFirst(inputSamples + sampleStart, contextBlock,
                                      scratch, sampleCount);
            (void)SquarePamFloatBufferSelectorZero(scratch, scratch, sampleCount);
            float inputEnergy = 0.0f;
            (void)SumPsychoacousticFloatRange(
                scratch, static_cast<std::uint32_t>(sampleCount), &inputEnergy);
            (void)ScalePamFloatBufferSelectorZero(
                contextBlock, gain, scratch, sampleCount);
            subtractSecondMinusFirst(blockOutput, scratch, scratch, sampleCount);
            (void)SquarePamFloatBufferSelectorZero(scratch, scratch, sampleCount);
            float outputEnergy = 0.0f;
            (void)SumPsychoacousticFloatRange(
                scratch, static_cast<std::uint32_t>(sampleCount), &outputEnergy);

            float peak = divideFloat(inputEnergy, inputLevel);
            const float outputPeak = addFloat(divideFloat(outputEnergy, outputLevel),
                                              outputLevelOffset);
            if (peak <= outputPeak)
                peak = outputPeak;
            float decibels = addFloat(
                ApproximatePowerDb(&peak, data.powerDbTables), decibelOffset);
            if (windowMode != 2 && column < 8) {
                const float scale = readValue<std::uint8_t>(context, 0x2a00) != 0
                    ? alternateLevelScale : defaultLevelScale;
                decibels = multiplyFloat(decibels, scale);
            }
            if (decibels < 0.0f)
                decibels = 0.0f;
            const float power = multiplyFloat(multiplyFloat(decibels, powerScale), decibels);
            writeValue<float>(context, 0x2004 + cell * 4, power);
            float cappedPower = power;
            if (powerCap < cappedPower)
                cappedPower = powerCap;
            cappedPower = multiplyFloat(cappedPower, holdScale);

            if (windowMode == 2) {
                // Short history is indexed by the short-band column. The long-to-short
                // mapping is used only when transferring history at a mode change.
                const std::int64_t historyOffset =
                    0x2494 + static_cast<std::int64_t>(column) * 4;
                const float previous = readValue<float>(context, historyOffset);
                const float held = maximumFloat(power,
                    addFloat(multiplyFloat(previous, holdDecay), cappedPower));
                writeValue<float>(context, historyOffset, held);
                writeValue<float>(context, 0x21e4 + cell * 4, held);
            } else {
                const float previous = readValue<float>(context, 0x23c4 + cell * 4);
                const float held = maximumFloat(power,
                    addFloat(multiplyFloat(previous, holdDecay), cappedPower));
                writeValue<float>(context, 0x23c4 + cell * 4, held);
            }
            ++floorPointer;
        }

        if (windowMode != 2) {
            if (readValue<std::uint8_t>(context, 0x2a00) == 0) {
                const std::int32_t bandCount = readValue<std::int32_t>(context, 0x2718);
                const std::uint16_t* bandIds = reinterpret_cast<const std::uint16_t*>(
                    byteAddress(context, 0x26b0));
                std::int32_t bandIndex = 0;
                std::int32_t previousEnd = 0;
                while (bandIndex < bandCount) {
                    const std::uint16_t band = bandIds[bandIndex];
                    float maximum = minimumSentinel;
                    do {
                        maximum = maximumFloat(maximum,
                            readValue<float>(context, 0x23c4 +
                                static_cast<std::int64_t>(bandIndex) * 4));
                        ++bandIndex;
                    } while (bandIndex < bandCount && band == bandIds[bandIndex]);
                    for (std::int32_t index = previousEnd; index < bandIndex; ++index)
                        writeValue<float>(context, 0x23c4 + static_cast<std::int64_t>(index) * 4,
                                          maximum);
                    previousEnd = bandIndex;
                }
            }
            for (std::int32_t column = 0; column < rowColumnCount; ++column) {
                const std::uint32_t level = readValue<std::uint32_t>(
                    context, 0x23c4 + static_cast<std::int64_t>(column) * 4);
                writeValue<std::uint32_t>(context,
                    0x21e4 + static_cast<std::int64_t>(column) * 4, level);
            }
        }

        for (std::int32_t column = rowColumnCount; column < inputStride; ++column) {
            const std::int64_t cell = linearCellIndex(row, inputStride, column);
            const std::int32_t sampleStart = readValue<std::int32_t>(inputData, 0x7d8 + cell * 4);
            const std::int32_t sampleCount = readValue<std::int32_t>(inputData, 0x5f8 + cell * 4);
            for (std::int32_t sample = 0; sample < sampleCount; ++sample)
                writeValue<float>(context, static_cast<std::int64_t>(sampleStart + sample) * 4, 0.0f);
        }
        accumulatedRows += rowHeight;
        const std::int32_t nextRow = row + 1;
        const std::int64_t lastIndex = static_cast<std::int64_t>(inputStride) * nextRow;
        cursor = readValue<std::int32_t>(inputData, 0x7d4 + lastIndex * 4) +
                 readValue<std::int32_t>(inputData, 0x5f4 + lastIndex * 4);
    }
    return nullptr;
}

void* processConfiguredRows(void* object,
                            void* copyDestination,
                            void* clearDestination,
                            void* output132c,
                            void* outputZeroA,
                            void* output1000,
                            void* outputOnes,
                            void* output1790,
                            void* outputZeroB,
                            const void* config,
                            void* stateFlagsA,
                            void* stateFlagsB)
{
    const std::int32_t rowCount = readValue<std::int32_t>(config, 0x5d4);
    const std::int32_t columnCount = readValue<std::int32_t>(config, 0x5d0);
    const std::int32_t rowStride = readValue<std::int32_t>(config, 0x5cc);
    const std::uint32_t finalValue = readValue<std::uint32_t>(config, 0x5c0);
    for (std::int32_t row = 0; row < rowCount; ++row) {
        std::int32_t column = 0;
        for (; column < columnCount; ++column) {
            const std::int64_t cell = linearCellIndex(row, rowStride, column);
            const std::int32_t copyOffset = readValue<std::int32_t>(config, 0x7d8 + cell * 4);
            const std::int32_t copyCount = readValue<std::int32_t>(config, 0x5f8 + cell * 4);
            const std::uint8_t state = readValue<std::uint8_t>(object, 0x11e0 + cell);
            writeValue<std::int32_t>(object, 0x1258 + static_cast<std::int64_t>(column) * 4,
                                     state);
            if (state == 1) {
                const std::uint32_t flagsA = readValue<std::uint32_t>(stateFlagsA, cell * 4);
                const std::uint32_t flagsB = readValue<std::uint32_t>(stateFlagsB, cell * 4);
                writeValue<std::uint32_t>(stateFlagsA, cell * 4,
                                          (flagsA & 0xfffffffau) | 2u);
                writeValue<std::uint32_t>(stateFlagsB, cell * 4, flagsB | 0x20u);
                const std::int64_t byteOffset = static_cast<std::int64_t>(copyOffset) * 4;
                const std::size_t byteCount = static_cast<std::size_t>(copyCount) * 4u;
                std::memmove(byteAddress(copyDestination, byteOffset),
                             byteAddress(object, byteOffset), byteCount);
                std::memset(byteAddress(clearDestination, byteOffset), 0, byteCount);
                writeValue<std::uint32_t>(output132c, cell * 4,
                                          readValue<std::uint32_t>(object, 0x132c + cell * 4));
                writeValue<std::uint32_t>(outputZeroA, cell * 4, 0);
                writeValue<std::uint32_t>(output1000, cell * 4,
                                          readValue<std::uint32_t>(object, 0x1000 + cell * 4));
                writeValue<std::uint32_t>(outputOnes, cell * 4, 0x3f800000u);
                writeValue<std::uint32_t>(output1790, cell * 4,
                                          readValue<std::uint32_t>(object, 0x1790 + cell * 4));
                writeValue<std::uint32_t>(outputZeroB, cell * 4, 0);
            } else {
                writeValue<std::uint32_t>(object, 0x1a64 + cell * 4, 0x80000000u);
                writeValue<std::uint8_t>(object, 0x19ec + cell, 0);
                writeValue<std::uint8_t>(object, 0x11e0 + cell, 0);
            }
        }
        for (; column < rowStride; ++column) {
            writeValue<std::uint32_t>(object, 0x1a64 + static_cast<std::int64_t>(column) * 4,
                                      0x80000000u);
            writeValue<std::uint8_t>(object, 0x19ec + column, 0);
            writeValue<std::uint8_t>(object, 0x11e0 + column, 0);
        }
        if (columnCount < 0x34) {
            for (std::int32_t index = columnCount; index < 0x34; ++index)
                writeValue<std::uint32_t>(object,
                    0x1258 + static_cast<std::int64_t>(index) * 4, 0xffffffffu);
        }
    }
    writeValue<std::uint32_t>(object, 0x1328, finalValue);
    return nullptr;
}

void* reportElementFailure(const PamChannelToolBindings& bindings,
                           const int line,
                           void* error)
{
    return reportPamError(bindings, kToolMainSourceFile, line, error);
}

}  // namespace

const PamChannelToolStaticData& NativePamChannelToolStaticData() noexcept
{
    static const PamChannelToolStaticData data = [] {
        PamChannelToolStaticData value{};
        value.ratioThresholdBits = kRatioThresholdBits;
        value.ratioThresholdWordCount = kRatioThresholdWords;
        value.gainTableBits = kGainTableBits;
        value.gainTableWordCount = kGainTableWords;
        value.floatConstantBits[static_cast<std::uint32_t>(PamChannelToolFloatConstant::MinimumSentinel)] = 0xf149f2cau;
        value.floatConstantBits[static_cast<std::uint32_t>(PamChannelToolFloatConstant::BoostThreshold)] = 0x3dccccddu;
        value.floatConstantBits[static_cast<std::uint32_t>(PamChannelToolFloatConstant::BoostMultiplier)] = 0x40000000u;
        value.floatConstantBits[static_cast<std::uint32_t>(PamChannelToolFloatConstant::ScalarEpsilon)] = 0x3f800000u;
        value.floatConstantBits[static_cast<std::uint32_t>(PamChannelToolFloatConstant::RatioEpsilon)] = 0x3a83126fu;
        value.floatConstantBits[static_cast<std::uint32_t>(PamChannelToolFloatConstant::RatioFloor)] = 0x3f9837f0u;
        value.floatConstantBits[static_cast<std::uint32_t>(PamChannelToolFloatConstant::RatioLowerBound)] = 0x3f5744fdu;
        value.floatConstantBits[static_cast<std::uint32_t>(PamChannelToolFloatConstant::RatioCeiling)] = 0x46d744fdu;
        value.floatConstantBits[static_cast<std::uint32_t>(PamChannelToolFloatConstant::RatioStepFloor)] = 0x3fd744fdu;
        value.floatConstantBits[static_cast<std::uint32_t>(PamChannelToolFloatConstant::NormalizationEpsilon)] = 0x00800000u;
        value.floatConstantBits[static_cast<std::uint32_t>(PamChannelToolFloatConstant::BlockFloorScale)] = 0x3fb33333u;
        value.floatConstantBits[static_cast<std::uint32_t>(PamChannelToolFloatConstant::DecibelOffset)] = 0x40400000u;
        value.floatConstantBits[static_cast<std::uint32_t>(PamChannelToolFloatConstant::OutputLevelOffset)] = 0x38d1b717u;
        value.floatConstantBits[static_cast<std::uint32_t>(PamChannelToolFloatConstant::AlternateLevelScale)] = 0x3fc00000u;
        value.floatConstantBits[static_cast<std::uint32_t>(PamChannelToolFloatConstant::DefaultLevelScale)] = 0x3fa66666u;
        value.floatConstantBits[static_cast<std::uint32_t>(PamChannelToolFloatConstant::PowerScale)] = 0x3c1374bcu;
        value.floatConstantBits[static_cast<std::uint32_t>(PamChannelToolFloatConstant::PowerCap)] = 0x40a00000u;
        value.floatConstantBits[static_cast<std::uint32_t>(PamChannelToolFloatConstant::HoldScale)] = 0x3dccccd0u;
        value.floatConstantBits[static_cast<std::uint32_t>(PamChannelToolFloatConstant::HoldDecay)] = 0x3f666666u;
        value.powerDbTables = NativeApproximatePowerDbTables();
        return value;
    }();
    return data;
}

void* ProcessPamChannelsAndElements(const void* layoutDescription,
                                    void** channelTable,
                                    const std::int32_t mode,
                                    void* context,
                                    const PamChannelToolBindings& bindings)
{
    if (mode != 0x20 && mode != 0x40 && mode != 0x60) {
        void* error = makePamError(bindings, kToolMainSourceFile, 0x27e,
                                   "unsupported ProcessPamChannelsAndElements mode");
        return reportElementFailure(bindings, 0x27e, error);
    }
    if (layoutDescription == nullptr || channelTable == nullptr ||
        !validStaticData(bindings.staticData)) {
        void* error = makePamError(bindings, kToolMainSourceFile, 0x27e,
                                   "invalid ProcessPamChannelsAndElements bindings");
        return reportElementFailure(bindings, 0x27e, error);
    }

    const std::uint32_t channelCount = readValue<std::uint32_t>(layoutDescription, 0);
    for (std::uint32_t channelIndex = 0; channelIndex < channelCount; ++channelIndex) {
        void* const channel = channelTable[channelIndex];
        const std::int32_t rowCount = readValue<std::int32_t>(channel, 0x5d4);
        const std::int32_t columnCount = readValue<std::int32_t>(channel, 0x5d0);
        const std::int32_t rowStride = readValue<std::int32_t>(channel, 0x5cc);
        for (std::int32_t row = 0; row < rowCount; ++row) {
            for (std::int32_t column = 0; column < columnCount; ++column) {
                const std::int64_t cell = linearCellIndex(row, rowStride, column);
                const std::int32_t sampleOffset = readValue<std::int32_t>(
                    channel, 0x7d8 + cell * 4);
                const std::int32_t sampleCount = readValue<std::int32_t>(
                    channel, 0x5f8 + cell * 4);
                const float* samples = readValue<const float*>(channel, 0) + sampleOffset;
                const float* thresholds = reinterpret_cast<const float*>(
                    byteAddress(channel, 0x1f8 + cell * 4));
                float* output = reinterpret_cast<float*>(byteAddress(channel, 0x3d8 + cell * 4));
                const std::uint32_t modeBits = static_cast<std::uint32_t>(mode);
                const std::int32_t metricSelector =
                    ((modeBits - 0x20u) & 0xffffffdfu) == 0 && bindings.stereoSelection != nullptr
                        ? bindings.stereoSelection->cpuSelector : 0;
                void* error = DispatchPamBandProduct(
                    samples, thresholds, sampleCount, output, bindings.errorFactory,
                    metricSelector);
                if (error != nullptr) {
                    error = reportPamError(bindings, kToolMainSourceFile, 0x27e, error);
                    if (error != nullptr)
                        return reportPamError(bindings, kToolMainSourceFile, 0x2a3, error);
                    row = rowCount;
                    break;
                }
            }
        }
    }

    const std::uint32_t elementCount = readValue<std::uint32_t>(layoutDescription, 4);
    const void* const elements = readValue<const void*>(layoutDescription, 16);
    for (std::uint32_t index = 0; index < elementCount; ++index) {
        const std::int64_t elementOffset = static_cast<std::int64_t>(index) * 0x50;
        const std::int32_t type = readValue<std::int32_t>(elements, elementOffset);
        if (type == 0 || type == 2 || type == 3 || type == 5)
            continue;
        if (type != 1) {
            return makePamError(bindings, kToolMainSourceFile, 0x2d8,
                                "unhandled element type");
        }

        const std::int32_t channelIndexA = readValue<std::int32_t>(elements, elementOffset + 8);
        const std::int32_t channelIndexB = readValue<std::int32_t>(elements, elementOffset + 12);
        void* const channelA = channelTable[channelIndexA];
        void* const channelB = channelTable[channelIndexB];
        void* const selectionState = readValue<void*>(elements, elementOffset + 0x40);
        void* const analysisContext = readValue<void*>(elements, elementOffset + 0x48);
        const std::int32_t runSelection = readValue<std::int32_t>(elements, elementOffset + 0x24);
        const std::int32_t runRefinement = readValue<std::int32_t>(elements, elementOffset + 0x28);
        const bool activeA = readValue<std::uint8_t>(channelA, 0x5b8) != 0;
        const bool activeB = readValue<std::uint8_t>(channelB, 0x5b8) != 0;

        const bool bothActive = activeA && activeB;
        void* error = nullptr;
        if (runRefinement != 0 && bothActive) {
            if (analysisContext == nullptr) {
                error = makePamError(bindings, kStereoSourceFile, 0x1c1,
                                     "missing stereo analysis context");
                error = reportElementFailure(bindings, 0x1c1, error);
                if (error != nullptr)
                    return error;
                continue;
            }
            writeValue<void*>(channelB, 0xbc8, byteAddress(analysisContext, 0x19ec));
            error = processSpecialValueProducer(
                analysisContext, channelA, channelB, *bindings.staticData);
            if (error != nullptr) {
                error = reportElementFailure(bindings, 0x1c1, error);
                if (error != nullptr)
                    return error;
                continue;
            }
        }

        if (runSelection != 0 && bothActive) {
            if (selectionState == nullptr || bindings.stereoSelection == nullptr) {
                error = makePamError(bindings, kStereoSourceFile, 0x1d1,
                                     "missing stereo-selection state or bindings");
            } else {
                void* const candidateA = readValue<void*>(
                    channelTable, 0x40ll + static_cast<std::int64_t>(channelIndexA) * 8);
                void* const candidateB = readValue<void*>(
                    channelTable, 0x40ll + static_cast<std::int64_t>(channelIndexB) * 8);
                error = UpdatePamStereoBandSelections(
                    static_cast<std::uint8_t*>(selectionState),
                    static_cast<std::uint8_t*>(channelA),
                    static_cast<std::uint8_t*>(channelB),
                    static_cast<std::uint8_t*>(candidateA),
                    static_cast<std::uint8_t*>(candidateB),
                    static_cast<float*>(context), 0, mode,
                    *bindings.stereoSelection);
            }
            if (error != nullptr) {
                error = reportElementFailure(bindings, 0x1d1, error);
                if (error != nullptr)
                    return error;
            }
        }

        if (runRefinement == 0 || !bothActive)
            continue;

        if (analysisContext == nullptr)
            continue;
        error = ProcessPamStereoRefinement(
            analysisContext, byteAddress(channelA, 0x3d8), byteAddress(channelB, 0x3d8),
            channelA, channelB, bindings);
        if (error != nullptr) {
            error = reportElementFailure(bindings, 0x1df, error);
            if (error != nullptr)
                return error;
            continue;
        }

        error = processConfiguredRows(
            analysisContext, readValue<void*>(channelA), readValue<void*>(channelB),
            byteAddress(channelA, 0x18), byteAddress(channelB, 0x18),
            byteAddress(channelA, 0x1f8), byteAddress(channelB, 0x1f8),
            byteAddress(channelA, 0x3d8), byteAddress(channelB, 0x3d8),
            channelA, byteAddress(channelA, 0x9d4), byteAddress(channelB, 0x9d4));
        if (error != nullptr) {
            error = reportElementFailure(bindings, 0x1ef, error);
            if (error != nullptr)
                return error;
        }
    }
    return nullptr;
}

}  // namespace catb::aac::recovered
